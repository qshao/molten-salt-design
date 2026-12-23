"""NaF-CsF sensitivity to temperature offsets, selected readings and partial enthalpy paths."""

import csv
import json
from math import log
from analysis import D, OUT, solve
import pandas as pd

import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.integrate import quad
from scipy.optimize import brentq

root = OUT
with (root / "primary_states.csv").open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 91 and len({r["id"] for r in rows}) == 91
data = {
    r["id"]: (
        0.4 if r["id"] in ("57", "69") else float(r["x"]),
        float(r["observed"]),
        -1 if r["source"] == "Lipkina" else 1,
    )
    for r in rows
    if r["system"] == "NC-F"
}
assert len(data) == 22
info = json.loads((D / "calculator/constants.json").read_text())
p = info["liquids"]["NC-F"]
c, Te, R = p["x_e"], p["T_e"], info["R"]
X = P([0, 1])
Z = X * (1 - X)
H = P(p["H"]) + p["strain"] * Z * (X - c) ** 2
assert p["S"] == [0.0]
partial = [H + (1 - i - X) * H.deriv() for i in (0, 1)]


def L(x, T, i=0):
    a, b, d, e, g = info["fusion"][p["salts"][i]]
    return -log((x, 1 - x)[i]) - (
        a + b * T + d * T * T + e * T * log(T) + g / T + partial[i](x)
    ) / (R * T)


def interval(j, offset):
    x, t, d = data[j]
    return (L(x, t + d * offset - 24), L(x, t + d * offset + 24))


def limit(j):
    x, t, d = data[j]
    ref = brentq(lambda T: L(x, T), Te, 1300)
    print("ID", j, "reference T, observed minus reference", ref, t - ref)
    return abs(ref - t) - 24


s1, s2, s3 = map(limit, ["57", "68", "55"])
assert 0 < s1 < s2 < s3
print("s1, s2, s3", s1, s2, s3)


def minimum(poly, lo, hi):
    points = [lo, hi] + [
        z.real for z in poly.deriv().roots() if abs(z.imag) < 1e-9 and lo < z.real < hi
    ]
    return min(poly(t) for t in points)


for i, salt in enumerate(p["salts"]):
    a, b, d, e, g = info["fusion"][salt]
    assert d > 0 and g <= 0  # pure fusion heat is concave
    bound = min(a - d * T * T - e * T + 2 * g / T for T in (600, 1300)) + minimum(
        partial[i], 0, 1
    )
    print(salt, "dissolution heat lower bound (J/mol)", bound)
    assert bound > 16640
    assert abs(L(c, Te, i)) < 1e-10


def evaluate(s):
    # Fixed 24 K tolerance. Positive s moves Lipkina down and Deadmore and Machin up.
    keys = ["57", "68", "55", "66", "64"]
    xs = [c] + [data[j][0] for j in keys] + [1.0]
    a = max(0.0, interval("57", s)[0])
    b = min(0.0, interval("68", s)[1])
    d = max(0.0, interval("55", s)[0])
    e = interval("64", s)[0]
    vals = [0.0, a, b, d, min(interval("66", s)[1], d), e, 0.0]
    vals = [0.0 if abs(v) < 1e-11 else v for v in vals]
    return verify(s, xs, vals)


summaries = []
paths = []
profiles = []


def verify(s, xs, vals, heat=False, omit=(), original=False):
    name = (
        ("heat_5" if vals[4] < 0 else "heat_3")
        if heat
        else ("omit_68" if omit else "offset_" + str(round(s, 6)))
    )
    if original:
        name = "heat_S12"

    def q(x):
        if x <= c or x >= 1:
            return 0.0
        k = np.searchsorted(xs, x) - 1
        u = log(x / xs[k]) / log(xs[k + 1] / xs[k])
        return vals[k] + (vals[k + 1] - vals[k]) * u * u * (3 - 2 * u)

    # Gibbs-Duhem from the eutectic. On each subinterval dq = 6 u(1-u) delta_q du.
    def other(x):
        total = 0.0
        for lo, hi, dq in zip(xs, xs[1:], np.diff(vals)):
            if x <= lo:
                break

            def integrand(u):
                t = lo * (hi / lo) ** u
                return -t / (1 - t) * 6 * u * (1 - u) * dq

            total += quad(
                integrand, 0, min(1.0, log(x / lo) / log(hi / lo)), epsabs=1e-12
            )[0]
        return total

    gamma = 1.0
    for T in (600, 1300):
        base = 1 + Z * H.deriv(2) / (R * T)
        gamma = min(gamma, minimum(base, 0, c))
        for lo, hi, dq in zip(xs, xs[1:], np.diff(vals)):
            gamma = min(
                gamma,
                minimum(base, lo, hi)
                + min(0.0, 1.5 * dq / log(hi / lo) / (R * T if heat else 1)),
            )
    assert gamma > 0
    if heat:
        maximum = max(abs(other(t)) for t in xs)
        print("Max NaF, CsF partial enthalpy corrections", max(map(abs, vals)), maximum)
        assert max(map(abs, vals)) < 142 and maximum < 1204
        for x in np.unique(np.r_[xs, np.linspace(c, 1, 421)]):
            profiles.append(dict(case=name, x=x, NaF=q(x), CsF=other(x)))
    out = []
    for j, (x, t, sign) in data.items():
        if j in omit:
            continue
        i = int(x < c)
        inc = q(x), other(x)
        T = brentq(lambda t: L(x, t, i) - inc[i] / (R * t if heat else 1), Te, 1300)
        competitor = inc[1 - i] / (R * T if heat else 1) - L(x, T, 1 - i)
        error = T - (t + sign * s)
        assert competitor < 0 and abs(error) <= 24 + 1e-8, (j, error)
        out.append(
            dict(
                case=name,
                offset=s,
                id=j,
                x=x,
                original=t,
                scenario=t + sign * s,
                T=T,
                error=error,
                q_NaF=inc[0] / (R * T if heat else 1),
                q_CsF=inc[1] / (R * T if heat else 1),
                competing_D_over_RT=competitor,
            )
        )
    delta = np.diff(vals)
    turns = int(np.count_nonzero(np.diff(np.sign(delta[abs(delta) > 1e-10]))))
    print(
        "turns, gamma bound, max error, max competing D/RT",
        turns,
        gamma,
        max(abs(r["error"]) for r in out),
        max(r["competing_D_over_RT"] for r in out),
    )
    summaries.append(
        dict(
            case=name,
            offset=s,
            n=len(out),
            turns=turns,
            gamma_bound=gamma,
            max_error=max(abs(r["error"]) for r in out),
            max_other=max(r["competing_D_over_RT"] for r in out),
            max_abs_dh_NaF=max(map(abs, vals)) if heat else 0.0,
            max_abs_dh_CsF=maximum if heat else 0.0,
        )
    )
    paths.extend(out)


for s in [0, s1, s2, 5]:
    evaluate(s)


def hlimit(j, upper=False):
    x, t, _ = data[j]
    T = t + (24 if upper else -24)
    return R * T * L(x, T)


indices = ["57", "68", "55", "65", "64"]
verify(
    0,
    [c] + [data[j][0] for j in indices] + [0.9, 1],
    [0, hlimit("57"), hlimit("68", True), hlimit("55"), -35, hlimit("64"), 0, 0],
    heat=True,
)
verify(
    0,
    [c] + [data[j][0] for j in indices] + [0.9, 1],
    [
        0,
        hlimit("57"),
        hlimit("68", True),
        hlimit("55"),
        hlimit("64"),
        hlimit("64"),
        0,
        0,
    ],
    heat=True,
)
verify(
    0,
    [c] + [data[j][0] for j in ["57", "55", "66", "64"]] + [1],
    [
        0,
        interval("57", 0)[0],
        interval("55", 0)[0],
        interval("66", 0)[1],
        interval("64", 0)[0],
        0,
    ],
    omit=["68"],
)


verify(
    0,
    [c] + [data[j][0] for j in ["57", "68", "55", "66", "64"]] + [1],
    [
        0,
        hlimit("57"),
        hlimit("68", True),
        hlimit("55"),
        hlimit("66", True),
        hlimit("64"),
        0,
    ],
    heat=True,
    original=True,
)
pd.DataFrame(profiles).to_csv(OUT / "partial_heat_profiles.csv", index=False)


def strain(x):
    return p["strain"] * (1 - x) ** 2 * (x - c) * (3 * x - c)


pd.DataFrame(summaries).to_csv(OUT / "conditional.csv", index=False)
pd.DataFrame(paths).to_csv(OUT / "conditional_states.csv", index=False)
changes = []
for j in ("57", "68", "55"):
    x, t, _ = data[j]
    upper = j == "68"
    dh = strain(x)
    base = hlimit(j, upper)
    changes.append(
        dict(
            id=j,
            x=x,
            strain=dh,
            partial_limit=base,
            without_strain=base + dh,
            q_without_strain=(base + dh) / (R * (t + 24 if upper else t - 24)),
        )
    )
pd.DataFrame(changes).to_csv(OUT / "reference_heat.csv", index=False)

# Compare like compositions for the two expressions in the manuscript.
primary = pd.read_csv(OUT / "primary_states.csv", dtype={"id": str}).set_index("id")
extra = (
    pd.read_csv(OUT / "ledger.csv", dtype={"id": str})
    .query("archive_role=='additional'")
    .set_index("id")
)
extra["strain"] = [solve("NC-F", x, entropy=False)["T"] for x in extra.x]
extra["T"] = [solve("NC-F", x)["T"] for x in extra.x]
columns = ["system", "x", "observed", "strain", "T"]
expanded = pd.concat([primary[columns], extra[columns]])
assert expanded.index.is_unique and len(expanded) == 104
expanded.to_csv(OUT / "expanded_states.csv")
scores = []
for frame in [
    primary[primary.system == "NC-F"],
    extra,
    expanded[expanded.system == "NC-F"],
    primary,
    expanded,
]:
    for name in ("strain", "T"):
        e = frame[name] - frame.observed
        scores.append(
            dict(
                n=len(frame),
                model=name,
                rms=(e.pow(2).mean()) ** 0.5,
                worst=e.abs().max(),
                low=e.min(),
                low_id=e.idxmin(),
                high=e.max(),
                high_id=e.idxmax(),
                below10=(e.abs() < 10).sum(),
            )
        )
pd.DataFrame(scores).to_csv(OUT / "expanded_scores.csv", index=False)
