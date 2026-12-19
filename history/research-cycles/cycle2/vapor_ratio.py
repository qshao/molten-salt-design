"""Use the two measured cation channels with and without common flow scaling."""

from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq, minimize_scalar
from context41 import save, read, OUT, INPUT, R
from primary_vapor import BASE, compute
from surfaces import variants
from environments import catalog
from third36 import host, pure_pressure
from multi36 import increments, vapor

JTABLE = {"Li": (23, 24, 71), "Na": (35, 36, 82), "K": (19, 20, 69)}
DIXON = {r["phase"]: r for r in read(INPUT / "dixon_standard.csv")}
ACT = 0.043


@lru_cache(None)
def janaf(no):
    rows = [
        list(map(float, list(r.values())[1:]))
        for r in read(BASE / "janaf.csv")
        if int(r["table"][2:]) == no
    ]
    x = np.array(rows)
    if no in (19, 23, 35):
        (k,) = np.flatnonzero(np.diff(x[:, 0]) == 0)
        x = x[k + 1 :]
    t, cp, s, h, hf = x.T
    return CubicHermiteSpline(t, hf + h - t * s, -s, extrapolate=False), t[0], cp[0]


def g(no, t):
    f, t0, cp = janaf(no)
    if t < t0:
        assert no in (19, 23, 35)
        return float(f(t0) + (t - t0) * f(t0, 1) + cp * ((t - t0) - t * np.log(t / t0)))
    return float(f(t))


@lru_cache(1024)
def reference(el, t, cond="JANAF"):
    if el == "Cs" or cond == "Dixon":
        row = DIXON[el + "_l"]
        assert all(float(row[c]) == 0.0 for c in "bcde")
        dh, ds = increments(t, 298.15, float(row["a"]), 0, 0)
        gl = float(row["H"]) + dh - t * (float(row["S"]) + ds)
    else:
        gl = g(JTABLE[el][0], t)
    if el == "Cs":
        gas = [vapor(i, t, "piecewise") for i in range(2)]
    else:
        gas = [g(no, t) for no in JTABLE[el][1:]]
    m, d = 1e5 * np.exp((np.array([gl, 2 * gl]) - gas) / (R * t))
    if el == "Cs" and t == 900:
        np.testing.assert_allclose((m, d), pure_pressure("piecewise"), rtol=1e-13)
    return m, d


def infer(el, t, p, cond="JANAF", mult=2):
    m, d = reference(el, t, cond)
    return 2 * p / (m + np.sqrt(m * m + 4 * mult * d * p))


def pressure(m, t, z=ACT, cond="JANAF", mult=2):
    s = "LNKC" if z else "LNK"
    x = host(z)[: len(s)]
    mu = m(s, "F", x, t)
    act = np.exp(mu / (R * t))
    out = {}
    for v, el in zip(act, ("Li", "Na", "K", "Cs")):
        a, b = reference(el, t, cond)
        out[el] = v * (a + mult * v * b)
        out[el + "_mono"] = v * a
        out[el + "_act"] = v
    return out


def joint(models, rows):
    raw = np.array([[r["Cs"], r["K"]] for r in rows[:2]])
    ratios = raw[:, 0] / raw[:, 1]
    data = []
    for tag, m in models.items():
        for cond, mult in [("JANAF", 2), ("Dixon", 2), ("JANAF", 0)]:
            for z in [ACT, 0.04]:
                for t in (885, 900, 915):
                    p = pressure(m, t, z, cond, mult)
                    pair = np.array([p["Cs"], p["K"]])
                    e = pair / raw
                    ratio = p["Cs"] / p["K"]
                    # Each run has its own hypothetical common multiplicative
                    # recovery. The minimax log error is half the contrast error.
                    residual = np.max(abs(np.log(ratio / ratios))) / 2
                    data.append(
                        dict(
                            model=tag,
                            liquid=cond,
                            mult=mult,
                            T=t,
                            z=z,
                            **p,
                            ratio=ratio,
                            contrast_lo=ratios.min(),
                            contrast_hi=ratios.max(),
                            log_rms=np.sqrt(np.mean(np.log(e) ** 2)),
                            worst_abs_Pa=np.max(abs(pair - raw)),
                            worst_factor=np.exp(np.max(abs(np.log(e)))),
                            Cs_raw_span=int(
                                raw[:, 0].min() <= p["Cs"] <= raw[:, 0].max()
                            ),
                            K_raw_span=int(
                                raw[:, 1].min() <= p["K"] <= raw[:, 1].max()
                            ),
                            ratio_span=int(ratios.min() <= ratio <= ratios.max()),
                            log_contrast_RMS=np.sqrt(
                                np.mean(np.log(ratio / ratios) ** 2)
                            ),
                            best_scale1=1 / np.sqrt(np.prod(e[0])),
                            best_scale2=1 / np.sqrt(np.prod(e[1])),
                            required_factor=np.exp(residual),
                        )
                    )
    save(OUT / "joint_vapor.csv", data)
    return [
        r
        for r in data
        if r["T"] == 900 and r["mult"] == 2 and r["liquid"] == "JANAF" and r["z"] == ACT
    ]


def offsets(models, rows):
    """Test whether a common temperature offset plausibly aligns both channels."""
    data = []
    for tag, m in models.items():
        for cond in ["JANAF", "Dixon"]:

            def pressure_at(t):
                p = pressure(m, t, ACT, cond)
                return np.array([p["Cs"], p["K"]])

            for r in rows[:2]:
                raw = np.array([r["Cs"], r["K"]])

                def err(t):
                    return np.max(abs(np.log(pressure_at(t) / raw)))

                tstar = minimize_scalar(err, bounds=(885.0, 915.0), method="bounded").x
                tstar = min([885.0, 915.0, tstar], key=err)

                def match(i):
                    def f(t):
                        return pressure_at(t)[i] - raw[i]

                    if f(800) * f(1000) > 0:
                        return ""
                    return brentq(f, 800.0, 1000.0)

                data.append(
                    dict(
                        model=tag,
                        liquid=cond,
                        sheet=r["sheet"],
                        cs_T=match(0),
                        k_T=match(1),
                        joint_T=tstar,
                        joint_factor=np.exp(err(tstar)),
                        ratio_at_best=np.divide(*pressure_at(tstar)),
                        original_factor=np.exp(err(900.0)),
                    )
                )
    save(OUT / "offsets_vapor.csv", data)


def controls(models, rows):
    table = []
    for r in rows[2:]:
        t = float(r["target_K"])
        for cond in ("JANAF", "Dixon"):
            for tag, m in models.items():
                p = pressure(m, t, 0.0, cond)
                for el in JTABLE:
                    v = r[el]
                    if v == 0:
                        continue
                    a = infer(el, t, v, cond)
                    gap = R * t * np.log(p[el + "_act"] / a)
                    table.append(
                        dict(
                            model=tag,
                            T=t,
                            liquid=cond,
                            el=el,
                            meas=v,
                            predicted=p[el],
                            monomer=p[el + "_mono"],
                            excess_over_signal=p[el] / v,
                            act=p[el + "_act"],
                            inferred=a,
                            gap_mu_Jmol=gap,
                        )
                    )
    save(OUT / "undoped_vapor.csv", table)


if __name__ == "__main__":
    models = {**variants(), **catalog()}
    rows = compute()
    data = joint(models, rows)
    for r in data:
        if r["model"] in (
            "study38",
            "SP",
            "SPplus",
            "T12_assign",
            "replace_LC-F",
            "T12_diff",
            "pair38",
        ):
            print(
                r["model"],
                *[
                    round(r[k], 5)
                    for k in ["Cs", "K", "ratio", "worst_factor", "required_factor"]
                ],
            )
    offsets(
        {
            k: m
            for k, m in models.items()
            if k
            in (
                "study38",
                "SP",
                "SPplus",
                "T12_assign",
                "replace_LC-F",
                "T12_diff",
                "pair38",
            )
        },
        rows,
    )
    controls(models, rows)
