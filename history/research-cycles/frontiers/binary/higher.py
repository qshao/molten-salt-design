"""Do the same binary temperature inputs carry to a common multicomponent liquid?"""

from dataclasses import dataclass
from project import c, R, OUT, pd, np, contact, EUT, invert, stats, stiffness
from edge_contact import CONTACT
from base_model import CORE
from functools import lru_cache
from itertools import product, combinations
from hold import rank, ids, splits
from collections import Counter
import sys

FOLDER = OUT / "mixtures"
FOLDER.mkdir(exist_ok=True)
g = c.decompose.__globals__
parent = c.Model()
term = g["term"]


@lru_cache(None)
def resolved(s, a, inputs):
    return [
        (s.index(i), s.index(j), v)
        for v in inputs
        for (i, j) in [contact(v).s]
        if a == contact(v).a and i in s and j in s
    ]


def radial(x, i, j, k, local, amp):
    u = k[i] + k[j]
    q = x[i] * x[j]
    if local:
        v = (1 + x[i] - x[j]) / 2
        den = k[j] + (k[i] - k[j]) * v
        d = (k[i] - k[j]) / den
        scale = 0.5 * u / den * amp
        return term(x, i, j, (scale, -scale * d, 2 * d * d * scale), 0.0, 0.0)
    den = k @ x
    z = 0.5 * u * amp / den
    h = k / den
    v = np.zeros(len(k))
    v[i] = x[j]
    v[j] = x[i]
    H = np.zeros((len(k), len(k)))
    H[i, j] = H[j, i] = 1.0
    return c.Derivative(
        q * z,
        z * (v - q * h),
        z * (H - np.outer(v, h) - np.outer(h, v) + 2 * q * np.outer(h, h)),
        0.0,
        0.0,
    )


@dataclass(frozen=True)
class Invariant(c.Canonical):
    inputs: tuple
    local: bool
    core: bool

    def affected(self, s, a):
        return (self.core and len(s) > 2) or bool(resolved(s, a, self.inputs))

    def calc(self, s, a, x, t):
        z = (CORE if self.core else parent).state(s, a, x, t)
        k = g["interaction"](s, a, t)[1]
        for i, j, J in resolved(s, a, self.inputs):
            inv = invert(contact(J), "mol", "rad")
            assert inv["valid"]
            z = z + radial(x, i, j, k, self.local, R * t * inv["variable"])
        return z


def library():
    options = {**c.ps.controls(), "core": Invariant((), True, True)}
    cost = {"core": 5}
    for core, local in product([True, False], [True, False]):
        for f in [*sorted(EUT), *c.ORDER]:
            if isinstance(f, str) and not core:
                continue
            inc = tuple(sorted(j for j in EUT if f == j or str(f) in contact(j).s))
            name = (
                ("core" if core else "parent")
                + ("_pair_" if local else "_bath_")
                + str(f)
            )
            options[name] = Invariant(inc, local, core)
            # Five/nine retained, one basis, one thermal and one extension, one choice of inputs, n amplitudes
            cost[name] = (5 if core else 9) + 4 + (1 if type(f) == int else 3)
    return options, cost


def controls():
    for j in sorted(EUT):
        invert(contact(j), "mol", "rad")
    ms, cost = library()
    rows = []
    for k, m in ms.items():
        rows.append(
            dict(
                model=k,
                count=cost.get(k, ""),
                inputs=" ".join(map(str, getattr(m, "inputs", ()))),
                permitted=k in ("study38", "SP") or cost[k] <= 10,
            )
        )
    c.save(FOLDER / "count.csv", rows)
    print(len(ms), flush=True)
    return ms, cost


def evaluate():
    ms, cost = controls()
    invalid = c.evaluate(ms, FOLDER)
    assert not invalid
    score()


def score():
    ms, cost = library()
    err = c.errors(FOLDER)
    ref = err["study38"]
    # Inputs themselves are never credited.
    masks = {
        "without13": ~np.isin(ids, sorted(EUT)),
        "descendants": np.array([len(c.DATA[i].s) > 2 for i in ids]),
    }
    summary = []
    fold = []
    agg = []
    data = []
    for part, b in masks.items():
        for k, d in err.items():
            summary.append(
                dict(
                    count=cost.get(k, ""),
                    **stats({i: d[i] for i in ids[b]}, k, ref, part),
                )
            )
        keys = ["study38"] + sorted(k for k, v in cost.items() if v <= 10)
        A = np.array([[err[k][i] for i in ids] for k in keys])
        cc = np.array([cost.get(k, 0) for k in keys])
        for axis in ["source", "provenance", "system", "cation", "halide"]:
            for mode in ["conditional", "drop_input"]:
                freq = {}
                seen = {}
                for group, mask in splits(axis):
                    test = mask & b
                    if not test.any():
                        continue
                    train = (~mask) & b
                    z = A.copy()
                    if mode == "drop_input":
                        avail = set(ids[mask])
                        for v, k in enumerate(keys):
                            if avail.intersection(getattr(ms[k], "inputs", ())):
                                z[v] = A[keys.index("core")]
                    for how, idx in rank(z, train, cc).items():
                        k = keys[idx]
                        e = dict(zip(ids[test], z[idx, test]))
                        freq.setdefault(how, Counter())[k] += 1
                        fold.append(
                            dict(
                                axis=axis,
                                group=group,
                                method=how,
                                mode=mode,
                                **stats(e, k, ref, part),
                            )
                        )
                        f = seen.setdefault(how, {})
                        for i, err_i in e.items():
                            if i not in f or abs(err_i) > abs(f[i]):
                                f[i] = err_i
                            data.append(
                                dict(
                                    axis=axis,
                                    group=group,
                                    method=how,
                                    mode=mode,
                                    part=part,
                                    model=k,
                                    id=i,
                                    error=err_i,
                                )
                            )
                for how, s in seen.items():
                    assert set(s) == set(ids[b])
                    agg.append(
                        dict(
                            axis=axis,
                            method=how,
                            mode=mode,
                            choices=str(dict(freq[how])),
                            **stats(s, "selector", ref, part),
                        )
                    )
    s = pd.DataFrame(summary)
    s.to_csv(FOLDER / "other.csv", index=False)
    pd.DataFrame(data).to_csv(FOLDER / "held_rows.csv", index=False)
    pd.DataFrame(fold).to_csv(FOLDER / "folds.csv", index=False)
    pd.DataFrame(agg).to_csv(FOLDER / "held.csv", index=False)
    print(
        s[s.panel == "without13"]
        .nsmallest(9, ["peak_K", "equal_system_rms_K"])[
            [
                "model",
                "count",
                "rms_K",
                "equal_system_rms_K",
                "peak_K",
                "below10",
                "above40",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    if "score" in sys.argv:
        score()
    else:
        evaluate()
