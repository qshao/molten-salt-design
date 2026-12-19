"""Analytical controls and matched comparison sensitivity checks."""

import itertools
import numpy as np
import pandas as pd
from audit import factors, DATA, OUT, MODELS, ps, R
from extract import INPUT
from extension import field, WIDTH


def controls():
    # Ideal chemical potentials. Two compositions on a single binary ray.
    x = np.array([0.3, 0.7])
    y = np.array([0.45, 0.55])
    b, f, old = factors(x, y, np.array([1.0, 0.0]))
    assert abs(f - b) < 1e-12 and old >= f - 1e-14
    assert factors(x, y, np.array([0.0, 1.0]))[1] < 1e-12
    # Synthetic one-crystal drive D/(RT)=log(x1)+H/R*(1/T-1/Tm)
    H = 30000.0

    def T(u):
        return 1 / (1 / 1100 - R / H * np.log(u))

    L = T(x[0]) + 10
    for extra, allowed in [(0, True), (50, False)]:
        U = T(y[0]) + extra - 10
        Q = H / R * (1 / L - 1 / U)
        assert L < U and bool(b > Q) == allowed
    # True curvature ratios for analytically integrable ideal + PSD quadratic.
    rng = np.random.default_rng(421)
    for _ in range(100):
        x, y, w = rng.dirichlet([2, 2, 2], 3)
        a = rng.standard_normal(3)
        m = 0.4
        # variance of a under any composition is at most range^2 /4
        M = m + np.ptp(a) ** 2 / 4

        def p(z):
            return m * np.log(z) + a * (a @ z) - 0.5 * (a @ z) ** 2

        b, f, _ = factors(x, y, w)
        assert w @ (p(y) - p(x)) <= m * b + (M - m) * f + 1e-12
    # Independent derivatives of the regularized envelope at an exact tie.
    x = np.array([0.35, 0.25, 0.4])
    X = np.array([x])
    q = np.array([[0.2, -0.1, -0.1125]])
    assert abs(x @ q[0]) < 1e-14

    def phi(z):
        from extension import V, C, LAM
        from scipy.optimize import minimize_scalar

        f = z @ q[0] - C * z @ np.log(z / x) - LAM / 2 * ((z - x) @ V) ** 2
        return -minimize_scalar(
            lambda u: -(u * f + 2 * WIDTH / 3 * (1 - u**1.5 - (1 - u) ** 1.5)),
            bounds=(0, 1),
            method="bounded",
        ).fun

    v = np.array([1.0, 0.0, -1.0])
    assert (
        abs((phi(x + 1e-8 * v) - phi(x - 1e-8 * v)) / 2e-8 - field(x, X, q)[0] @ v)
        < 1e-7
    )
    print("Analytic positive, negative, quadratic and tie controls passed")


def first_melting():
    # At a common temperature, express feed 518 using feed 515 and
    # the two remaining endmembers on the same all-solid facet.
    a, b = DATA[515], DATA[518]
    t = (a.t + b.t) / 2
    D = -20716 + 408.074 * t + 0.027977 * t**2 - 60.861 * t * np.log(t) - 14000 / t
    u = np.exp((D - 18895) / (R * t))
    assert D < 0 and 0 < u < 0.085
    M = np.array([[0, 0.5, u], [0, 0, 1 - u], [1, 0.5, 0]])
    z = np.linalg.solve(M, a.x)
    v = np.linalg.solve(M, b.x)
    assert min(z) > 0 and min(v) > 0
    beta = min(v / z)
    assert 0 < beta < 1 and np.allclose(beta * np.array(a.x) + M @ (v - beta * z), b.x)
    assert (b.t - a.t) / 2 == 10.5
    print("Shared facet at midpoint", t, beta, v - beta * z)


def chloride():
    raw = pd.read_csv(INPUT / "kang.csv").iloc[1:-1]
    for i in range(659, 674):
        v = DATA[i]
        r = raw.loc[np.isclose(raw.Rb_percent, 100 * v.x[1])].iloc[0]
        assert abs(float(r["liquid_" + v.tag.split("_")[1]]) + 273.15 - v.t) < 1e-8
    assert len(set(DATA[i].x for i in range(659, 674))) == 10


def extra():
    # Figure 11 digitization. Table 9 at x=0.05 is a scale check only.
    raw = pd.read_csv(INPUT / "dixon.csv")
    rows = []
    for u, y in [(0.05, 317.5), (0.10, 320.5)]:
        predicted = 900 - (y - 67) * 300 / (565 - 67)
        if u == 0.05:
            assert abs(predicted - 751.3) < 3
            continue
        x = np.array([0.465, 0.115, 0.42, 0]) * (1 - u)
        x[3] = u
        records = raw[(raw.table == "S6") & (raw.event == "liquidus") & (raw.Cs == u)]
        assert len(records) == 2
        for m in ["study38", "SP", "Dixon"]:
            value = (
                predicted
                if m == "Dixon"
                else ps.predict(MODELS[m], "LNKC", "F", x, 729.5)["predicted_K"]
            )
            for v in records.itertuples():
                assert max(abs(x - [v.Li, v.Na, v.K, v.Cs])) < 1e-9
                rows.append(
                    dict(
                        model=m,
                        mode=v.mode,
                        T_K=v.T,
                        width=v.width,
                        predicted=value,
                        error=value - v.T,
                        within_width=abs(value - v.T) <= v.width,
                        strict=abs(value - v.T) < 10,
                    )
                )
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "quaternary.csv", index=False)
    print(df.round(2).to_string(index=False))


def sensitivity():
    df = pd.read_csv(OUT / "matched.csv")
    df = df[df.panel.isin(["8a", "8b", "10a", "10b", "10c"])]
    same = []
    # Conservative interior of clearly labelled pure-primary regions in Figs 8 and 10.
    for key, ids, primary in [
        ("LiF", [735, 736, 737, 738, 739], "L"),
        ("NaF", list(range(751, 764)), "N"),
    ]:
        g = df[df.id.isin(ids)]
        assert (
            len(g) == len(ids)
            and (g.study38_phase == primary).all()
            and (g.SP_phase == primary).all()
        )
        for m in ("study38", "SP", "Dixon"):
            e = g[m].abs()
            same.append(
                dict(
                    phase=key,
                    model=m,
                    n=len(g),
                    rms=np.sqrt(np.mean(e**2)),
                    peak=e.max(),
                    strict=sum(e < 10),
                )
            )
    pd.DataFrame(same).to_csv(OUT / "primary_crystals.csv", index=False)
    rows = []
    for n in range(3):
        for omit in itertools.combinations(df.panel.unique(), n):
            z = df[~df.panel.isin(omit)]
            scores = {
                k: np.sqrt(np.mean(z[k] ** 2)) for k in ("study38", "SP", "Dixon")
            }
            rows.append(dict(omitted="+".join(omit) or "none", n=len(z), **scores))
    pd.DataFrame(rows).to_csv(OUT / "drop_panels.csv", index=False)
    print(pd.DataFrame(rows).head(6).round(2))


if __name__ == "__main__":
    controls()
    first_melting()
    chloride()
    extra()
    sensitivity()
