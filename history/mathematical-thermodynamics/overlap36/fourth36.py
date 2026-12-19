"""Sign-changing work of a fourth ion, with exact lower-rank limits."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
import numpy as np
from ladder35 import save, R
from arrests36 import (
    TESTS,
    host,
    hosts,
    LOW,
    supported,
    upper,
    tie,
    vapor,
    DATA,
    BASE_X,
)
from volume36 import Volume, base, shift, polar, cases, tangent
from multi36 import U, P, W
from rubidium36 import drives

PARENTS = {"C1": Volume(), "V1": TESTS["V1"], "V12": TESTS["V12"]}
INDEX = (19, 768, 520)
MULT = (1, 3, 6, 12, 24)
E = ("strain", "field")


@dataclass(frozen=True)
class Fourth:
    core: str
    n: int
    energy: str
    scale: int

    def __call__(self, s, a, x, t):
        return (
            TESTS[self.core](s, a, x, t)
            + delta(s, a, x, self.n, self.energy)[0] * self.scale
        )


@lru_cache(None)
def constants(s, a, energy):
    d, k, b, A, p, tm, h = polar(s, a)
    w = A if energy == "strain" else 6 * p / (1 - 0.5 * (b[:, None] + b[None, :]))
    return [(np.asarray(u), w[u[0], u[-1]]) for u in combinations(np.argsort(d), 4)]


def delta(s, a, x, n, energy):
    x = np.asarray(x)
    g = 0.0
    grad = np.zeros(len(s))
    H = np.zeros((len(s), len(s)))
    for ind, w in constants(s, a, energy):
        j = ind[-1]
        z = 1 - x[j]
        f = 1 - 2 * z**n if n else 1.0
        df = 2 * n * z ** (n - 1) if n else 0.0
        ddf = -2 * n * (n - 1) * z ** (n - 2) if n >= 2 else 0.0
        p = w * np.prod(x[ind])
        v = np.zeros_like(grad)
        v[ind] = 1 / x[ind]
        g += p * f
        grad += p * f * v
        grad[j] += p * df
        H += p * f * (np.outer(v, v) - np.diag(v * v))
        H[:, j] += p * df * v
        H[j, :] += p * df * v
        H[j, j] += p * ddf
    return grad + g - x @ grad, g, H


def witnesses():
    # All compositions of the proposed incipient liquid are explicit.
    out = []
    y = np.array([0.46, 0.23, 0.31])
    for src, u, t, event in hosts():
        temp = t - 10
        m, Y, d = supported("LNKC", "F", temp, LOW[3])
        dry = np.linalg.solve(Y.T, host(u))
        wet = np.linalg.solve(Y.T, host(u) - 0.01 * np.insert(y, 1, 0.0))
        assert min(*dry, *wet) > 0 and d < 1e-5
        for name, law in TESTS.items():
            gap = y @ (law("LKC", "F", y, temp) - m[[0, 2, 3]])
            out.append(
                [
                    name,
                    src,
                    u,
                    t,
                    temp,
                    min(dry),
                    min(wet),
                    d,
                    gap,
                    0.01 * gap,
                    int(gap < 0),
                ]
            )
    save(
        "fourth_face",
        "law source xCs target T dry_min wet_min surplus gap trial_change excludes_dry",
        out,
    )


def screen():
    points = [c for c in cases() if len(c[0]) >= 4]
    points.extend([("LNKC", "F", x) for x in [host(U), BASE_X]])
    for a in ("F", "Cl"):
        for seq in combinations("LNKRC", 4):
            points.extend(
                [
                    ("".join(seq), a, np.diff([0, *u, 8]) / 8)
                    for u in combinations(range(1, 8), 3)
                ]
            )
    temp = np.array([450.0, 750.0, 1200.0, 1500.0])

    def core(z, s, a, x, t, D):
        return np.eye(len(x) - 1) + D.T @ (base(s, a, x, t) + shift(z, s, a, x)[2]) @ D

    stats = {}
    for dim in [4, 5]:
        sub = [
            (s, a, x, t, tangent(x))
            for s, a, x in points
            if len(s) == dim
            for t in temp
        ]
        M = np.array([[core(z, *q) for q in sub] for z in PARENTS.values()])
        for n, energy in product(range(7), E):
            H = np.array(
                [
                    D.T @ delta(s, a, x, n, energy)[2] @ D / (R * t)
                    for s, a, x, t, D in sub
                ]
            )
            for i, c in enumerate(PARENTS):
                for scale in MULT:
                    law = Fourth(c, n, energy, scale)
                    v = np.linalg.eigvalsh(M[i] + scale * H)[:, 0]
                    s, a, x, t, _ = sub[v.argmin()]
                    stats[law, dim] = [len(v), v.min(), s, a, "/".join(map(str, x)), t]
    return stats


def scores():
    out = []
    checks = screen()
    m, Y, d = supported("LNKC", "F", 653.3, LOW[3])
    for core, n, energy, scale in product(PARENTS, range(7), E, MULT):
        law = Fourth(core, n, energy, scale)
        v4 = checks[law, 4]
        v5 = checks[law, 5]
        floor = min(v4[1], v5[1])
        gap = BASE_X @ (law("LNKC", "F", BASE_X, 653.3) - m)
        status, q = tie(LOW, law)
        low = np.nan
        if q is not None and status == "ok":
            x, low, Y, phi, typ, margin, other = q
            if (
                min(phi) < 0
                or min(min(np.linalg.solve(Y.T, host(u))) for _, u, _, _ in hosts()) < 0
            ):
                status = "wrong_cone"
        e = []
        ph = []
        rises = 0
        for i in INDEX:
            r = DATA[i]
            x = np.array(r.x)
            t, name = upper(law, r.s, r.a, x)
            ph.append(name)
            e.append(t - r.t)
            vals = [
                max(drives(r.s, r.a, law(r.s, r.a, x, v), v).values())
                for v in np.linspace(400.0, 1550.0, 47)
            ]
            rises += sum(np.diff(vals) >= 0)
        pressure = vapor(law)
        all3 = np.max(np.abs(e))
        all4 = max(all3, abs(e[0] + 4))
        onsets = np.array([low - t for src, u, t, k in hosts()])
        eligible = status == "ok" and floor > 0.1 and not rises
        out.append(
            [
                core,
                n,
                energy,
                scale,
                *v4,
                *v5,
                floor,
                int(floor > 0.1),
                rises,
                gap,
                status,
                low,
                abs(onsets).max(),
                *ph,
                *e,
                e[0] + 4,
                np.sqrt(np.mean(np.square(e))),
                all3,
                all4,
                int(all4 < 10),
                pressure,
                int(abs(pressure - P) <= W),
                int(eligible),
                int(eligible and all4 < 10 and abs(onsets).max() < 10),
            ]
        )
    save(
        "fourth",
        "law n energy scale n4 rel4 s4 a4 x4 t4 n5 rel5 s5 a5 x5 t5 floor stable rises trial_gap tie lower lower_peak S6_phase INL_phase chloride_phase S6_error INL_error chloride_error S6_cool rms3 peak3 peak4 upper_pass pressure pressure_pass screened joint",
        out,
    )


if __name__ == "__main__":
    witnesses()
    scores()
