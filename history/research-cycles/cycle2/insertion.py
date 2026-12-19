"""Necessary excess activity and curvature inequalities for an inserted salt.

All Gibbs energies relative to pure liquids, J/mol of formula units.
No numerical derivative of a tabulated temperature curve enters the test.
"""

import numpy as np
from scipy.integrate import quad

from context41 import R, OUT, DATA, save, states, drives
from surfaces import variants


def hmix(z):
    return z * np.log(z) + (1 - z) * np.log1p(-z)


def solidK(w, t, W):
    """Return K-Rb solid mixing Gibbs and its d/dw, w = potassium fraction."""
    if W == "pure":
        return 0.0, 0.0
    c = 16 * R * np.log(1.5) * (t - 1098) if W == "collective" else 0.0
    p = w * (1 - w)
    return (
        R * t * hmix(w) + p * (2500 + c * p),
        R * t * np.log(w / (1 - w)) + (1 - 2 * w) * (2500 + 2 * c * p),
    )


def fusion(t):
    d = drives("NKR", "F", np.zeros(3), t)
    return np.array([d[c] for c in "NKR"])


def inputs(x, t, W):
    z = x[1]
    u = x[[0, 2]] / (1 - z)
    w = z / (1 - x[0])
    f = fusion(t)
    v, dv = solidK(w, t, W)
    dry = -x @ f + (1 - x[0]) * v
    # Supporting plane through pure sodium and tangent to the K-Rb phase.
    face = -f + np.array([0, v + (1 - w) * dv, v - w * dv])
    assert abs(face @ x - dry) < 1e-7
    if W != "pure":
        check = states("NKR", "F", face, t, W)
        assert max(abs(check[key][0]) for key in ("N", "K+R")) < 1e-5
        assert max(v for v, _ in check.values()) < 1e-4
    return u, f, dry, face


def necessary(x, t, W, g0):
    z = x[1]
    b = z / (1 - z)
    rt = R * t
    p, f, dry, face = inputs(x, t, W)
    # Geometric mean of K activity coefficient, uniform in moles K added.
    cap = (dry - (1 - z) * g0 - rt * hmix(z)) / z
    last = face[1] - rt * np.log(z)
    diff = (g0 + p @ f[[0, 2]] + rt * np.log1p(-z)) / b
    return dict(
        max_mean=cap,
        max_gamma_mean=np.exp(cap / rt),
        min_lift=diff,
        min_gamma_ratio=np.exp(diff / rt),
        min_curvature=1 + b * diff / (rt * np.log1p(b)),
        tangent_end=last,
        tangent_gamma=np.exp(last / rt),
        tangent_lift=last - cap,
        tangent_ratio=np.exp((last - cap) / rt),
        min_slope=2 * diff / b,
        dry=dry,
    )


def evaluate(m, x, t, W):
    z = x[1]
    b = z / (1 - z)
    rt = R * t
    p, f, dry, face = inputs(x, t, W)
    base = m.state("NR", "F", p, t)
    g0 = base.g + rt * p @ np.log(p)
    term = m.state("NKR", "F", x, t)
    mu = term.mu(x)
    mean = (term.g - (1 - z) * base.g) / z
    last = mu[1]
    solvents = p @ (mu[[0, 2]] + rt * np.log(x[[0, 2]]))
    assert abs(solvents - g0 - rt * np.log1p(-z) - b * (mean - last)) < 1.0e-8
    d = necessary(x, t, W, g0)
    pure = (mu + rt * np.log(x)) + f
    sol = p @ pure[[0, 2]]
    assert abs(sol - b * (d["min_lift"] + mean - last)) < 1.0e-7
    gap = term.g + rt * x @ np.log(x) - dry
    assert abs(gap - z * (mean - d["max_mean"])) < 1.0e-7
    return dict(
        **d,
        g0=g0,
        mean=mean,
        end=last,
        lift=last - mean,
        gamma_mean=np.exp(mean / rt),
        gamma_end=np.exp(last / rt),
        gamma_ratio=np.exp((last - mean) / rt),
        avg_H=(term.enthalpy - (1 - z) * base.enthalpy) / z,
        avg_S=((term.enthalpy - (1 - z) * base.enthalpy) / z - mean) / t,
        mean_gap=mean - d["max_mean"],
        lift_gap=d["min_lift"] - last + mean,
        energy_gap=gap,
        solvent_drive=sol,
        sodium_drive=pure[0],
        rubidium_drive=pure[2],
    )


def integrals(m, x, t):
    """Independent path derivatives. All integrals are over b, not xK."""
    z = x[1]
    b = z / (1 - z)
    p = x[[0, 2]] / (1 - z)
    k = np.eye(3)[1]

    def along(v):
        y = np.array([p[0], v, p[1]]) / (1 + v)
        st = m.state("NKR", "F", y, t)
        mu = st.mu(y)[1]
        q = (k - y) @ st.h @ (k - y) / (1 + v)
        return mu, v * q, 1 + v * (1 + v) * q / (R * t)

    vals = evaluate(m, x, t, 2500)
    ans = []
    for j, key in enumerate(["mean", "lift"]):
        est, err = quad(lambda u: along(u)[j] / b, 0, b, epsabs=1e-8, epsrel=1e-10)
        ans.append(abs(est - vals[key]))
        assert ans[-1] < 1e-6 and err < 1.0e-5
    samples = [along(u) for u in np.linspace(1e-8, b, 101)]
    return dict(
        mean_check=ans[0],
        diff_check=ans[1],
        near0=samples[0][0],
        min_ratio=min(v[2] for v in samples),
        max_ratio=max(v[2] for v in samples),
        last_ratio=samples[-1][2],
    )


def binary_prior(x, t, T0, he_min, c):
    """Lower bound on g(Na,Rb) at p from a true eutectic and caloric floor."""
    z = x[1]
    p = x[[0, 2]] / (1 - z)
    eu = np.array(DATA[507].x)
    rel = p @ np.log(p / eu)
    assert t < T0 and c >= 0
    return -(t / T0) * p @ fusion(T0)[[0, 2]] + R * t * c * rel + (1 - t / T0) * he_min


def archive():
    x = np.array(DATA[524].x)
    marks = []
    integrals_table = []
    priors = []
    for name, m in variants().items():
        if name.startswith("replace") and name[8:] not in ("NR-F", "KR-F", "NK-F"):
            continue
        for t in [894.15, 904.15, 914.15]:
            for W in ["pure", 2500, "collective"]:
                r = evaluate(m, x, t, W)
                marks.append(dict(model=name, T_K=t, W=W, **r))
            integrals_table.append(dict(model=name, T_K=t, **integrals(m, x, t)))
    for t in [894.15, 904.15, 914.15]:
        for T0 in [930.15, 940.15, 950.15]:
            for he in [-1000.0, 0.0]:
                for c in [0.0, 0.2, 0.5, 1.0]:
                    base = binary_prior(x, t, T0, he, c)
                    r = necessary(x, t, 2500, base)
                    priors.append(
                        dict(
                            T_K=t,
                            T_binary=T0,
                            H_floor=he,
                            NR_min_curvature=c,
                            g0_floor=base,
                            **r,
                        )
                    )
    save(OUT / "insertion.csv", marks)
    save(OUT / "insertion_check.csv", integrals_table)
    save(OUT / "insertion_prior.csv", priors)
    return marks


if __name__ == "__main__":
    for r in archive():
        if r["W"] == 2500 and (r["T_K"] == 904.15 or r["model"] == "study38"):
            print(
                r["model"],
                r["T_K"],
                *[
                    round(r[k], 3)
                    for k in [
                        "max_mean",
                        "mean",
                        "lift",
                        "min_lift",
                        "min_curvature",
                        "tangent_end",
                        "energy_gap",
                        "solvent_drive",
                    ]
                ],
            )
