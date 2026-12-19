"""Traceable experiments, distinct reactions, and charge-sharing hypotheses."""

from dataclasses import dataclass
import numpy as np
from base28 import IN, read, save, metrics, SCORE
from induction import VOL, ht, BORN, EPS, AMP, capacity, LI, MELT, pivots, thermo, make
from shell_entropy import Mechanism
from budgets import ratios
from binary import liquidus
from bench import calc, topology, JUNCTION_FIELDS, SCORE_FIELDS
from evidence import dixon

HEAT = {
    "legacy": ("axis", "pim_bare", "fixed"),
    "vector": ("rotor", "distance_Z", "fixed"),
    "mixed": ("triple", "pim_energy", "fixed"),
    "budget": ("rotor", "pim_Z", "distance_bare"),
    "root": ("rotor", "pim_Z", "sqrt_pim_Z"),
    "contact": ("triple", "pim_energy", "site"),
}
SITES = {
    "equal": np.ones(5),
    "stub": ht.W,
    "count": ht.Z,
    "radius": ht.RAD,
    "space": VOL[:5],
    "charge": 1 / ht.Z,
    "noise": 1 / ht.W,
    "born": BORN / ht.Z,
    "field": BORN / (EPS * ht.Z),
    "variance": (BORN / ht.W) ** 2,
}


def energy(j, law):
    key, a, b = HEAT[law]
    s = dict(ratios(j))[b]
    n = AMP[a][j] / s**2
    return key, n, s


def weighted(x, j, rule):
    a, b = SITES[rule][[0, j]]
    v = a * x + b * (1 - x)
    return a * x / v, 2 * v / (a + b)


@dataclass(frozen=True)
class Offset:
    rule: str
    different: bool = False

    def __call__(self, j, x, key, n, s, shape):
        p, _ = weighted(x, j, self.rule)
        a = n * capacity(j, x, shape, key)
        tb = ht.REF[j][0]
        g0, h0 = pivots(j, key, s)

        def q(t):
            return (g0 - h0) / tb - (thermo(j, key, t, s)[0] - h0) / t

        w = p if self.different else x
        return (1 - 2 * p) ** 2 * a * (w * q(LI) + (1 - w) * q(MELT[j]))


@dataclass(frozen=True)
class Site:
    rule: str
    mode: str

    @property
    def title(self):
        return self.mode + "_" + self.rule

    def value(self, i, j, x):
        assert i == 0
        p, d = weighted(x, j, self.rule)
        name, channel, *n = self.mode.split("_")
        return d * Mechanism(name, channel, int(n[0]) if n else 0).value(i, j, p)


def candidate(
    j, law, rule="equal", mode="screen_axial", ref="SP", middle="carry", shape="H"
):
    key, n, s = energy(j, law)
    if j == 3:
        u = Offset(rule, mode == "same")
        return make(j, key, n, s, shape=shape, hold=u, ref=ref, middle=middle)
    if j == 4:
        return make(
            j, key, n, s, shape=shape, entropy=Site(rule, mode), ref=ref, middle=middle
        )
    raise ValueError(j)


def barton():
    for r in read("barton", IN):
        px, py = [int(r[k]) for k in ("px", "py")]
        x = (px - 56) / (1719 - 56)
        t = 1173.15 - (py - 51 + 3 * x) * 600 / 1004
        yield r["kind"], px, py, x, t, round(x * 20) / 20


def original(e, detail=False):
    assert e.j == 3
    x, t, y = np.array([r[3:] for r in barton() if r[0] == "high"]).T
    z = np.concatenate([x, y, x - 3 / 1663, x + 3 / 1663])
    u, s, h, k, v = liquidus(e, z)
    a, b, c, d = u.reshape(4, -1)
    low = np.maximum.reduce(
        [
            np.minimum(c, d) - t - 3 * 600 / 1004,
            t - 3 * 600 / 1004 - np.maximum(c, d),
            0 * t,
        ]
    )
    assert (s.reshape(4, -1) == s[: len(x)]).all()
    if detail:
        return [list(r) for r in zip(x, y, t, a, b, a - t, b - t, low, strict=True)]
    i = np.argmax(abs(a - t))
    return [
        *metrics(a - t),
        x[i],
        a[i] - t[i],
        *metrics(b - t)[::4],
        *metrics(low)[::4],
    ]


def errors(e, junctions):
    for r in read("contacts", IN):
        if int(r["j"]) != e.j:
            continue
        i = int(r["side"])
        x, t = float(r["xLi"]), float(r["T"])
        w = float(r["width"] or "nan")
        _, v, u, kind, *_ = junctions[i]
        expected = r["kind"]
        same = int(kind == expected) if expected != "unresolved" else ""
        yield [
            r["source"],
            i,
            x,
            t,
            w,
            expected,
            v,
            u,
            kind,
            v - x,
            u - t,
            (u - t) / w,
            same,
        ]


def associated(e, junctions):
    """S3 events are not all the same equilibrium. Keep phase assignments conditional."""
    assert e.j == 4
    for kind in ["eutectic", "allotropic transition"]:
        for r in dixon(3, kind):
            x, y, w = [float(r[k]) for k in ("Li", "T", "width")]
            if kind == "allotropic transition":
                # Only predicts a transition with both alpha and beta Gibbs references
                u = (
                    1000 / 1.33
                    if e.middle in ("D", "D_match", "D_parallel", "NK")
                    or getattr(e, "transform", False)
                    else np.nan
                )
                label = "split" if np.isfinite(u) else "single"
            else:
                # Outside the narrow field of the compound primary phase
                # low event for these nominal compositions.
                side = int(x < 0.5)
                _, a, u, label, *_ = junctions[side]
                if label == "buried":
                    u = np.nan
            yield [x, kind, y, w, label, u, u - y, (u - y) / w]


def hypotheses(j):
    for name in HEAT:
        for rule in SITES:
            if j == 3:
                for mode in ["retain", "same"]:
                    yield name, rule, mode
            else:
                for mode in [
                    "screen_axial",
                    "alpha_axial",
                    "volume_axial",
                    "alpha_axial_-1",
                    "pim_trans",
                ]:
                    yield name, rule, mode


def main():
    save("barton", "event px py xLi T nominal", barton())
    rows = []
    js = []
    inv = []
    obs = []
    for j in (3, 4):
        for name, rule, mode in hypotheses(j):
            e = candidate(j, name, rule, mode)
            key = [j, name, rule, mode]
            a, b = calc(e)
            rows.extend([key + r for r in a])
            junc = topology(e)
            js.extend([key + r for r in junc])
            inv.extend([key + r for r in errors(e, junc)])
            if j == 3:
                obs.append(key + original(e))
    head = "j law rule mode "
    save("weighted_phase", head + SCORE_FIELDS, rows)
    save("weighted_roots", head + JUNCTION_FIELDS, js)
    save(
        "weighted_contacts",
        head
        + "source side xLi T width reaction pred_xLi pred_T pred_type dx dT scaled correct",
        inv,
    )
    save(
        "weighted_barton",
        head
        + SCORE
        + " worst_xLi signed_worst nominal_rms nominal_peak read_rms read_peak",
        obs,
    )


if __name__ == "__main__":
    main()
