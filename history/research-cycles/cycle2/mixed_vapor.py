"""Test the gas explanation before drawing inferences on the liquid.

Reuse the balanced cyclic dimer calculation from consistency/exchange.py.
No Cs mixed-dimer spectroscopic input is assumed. Bracket by an exchange
threshold, the statistical factor two, and a Li-K magnitude stress test.
"""

from functools import lru_cache
import numpy as np
from scipy.constants import h, c, k, physical_constants, Avogadro
from scipy.optimize import least_squares
from context41 import R, read, save, OUT, drives, states
from primary_vapor import BASE, compute
from vapor_ratio import pressure, reference, ACT, variants, catalog, host

ELEMENTS = ("Li", "Na", "K", "Cs")
STOICH = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
F = 18.9984
MS = np.array([25.938, 41.988, 58.0967])
EH = physical_constants["Hartree energy"][0] * Avogadro
ROWS = read(BASE / "dimers.csv")
W = np.array(
    [[-0.5, -0.5, 0, 1, 0, 0], [-0.5, 0, -0.5, 0, 1, 0], [0, -0.5, -0.5, 0, 0, 1]]
)


def geometry(r):
    i, j = ELEMENTS.index(r["i"]), ELEMENTS.index(r["j"])
    m = np.array([MS[i] - F, MS[j] - F, F, F])
    a, b, ang = [float(r[x]) for x in ["r1_A", "r2_A", "angle_deg"]]
    y = a * np.sin(np.radians(ang) / 2)
    x = np.array(
        [
            [-np.sqrt(a * a - y * y), 0, 0],
            [np.sqrt(b * b - y * y), 0, 0],
            [0, y, 0],
            [0, -y, 0],
        ]
    )
    x -= m @ x / m.sum()
    moment = x.T @ (m[:, None] * x)
    inertia = np.eye(3) * np.trace(moment) - moment
    return m.sum(), np.sqrt(np.linalg.det(inertia)), 4 if i == j else 2


@lru_cache(None)
def exchange(t, level="MP2"):
    if level == "none":
        return np.zeros(3)
    if level == "statistical":
        return np.full(3, 2.0)
    m, i, s = np.array([geometry(r) for r in ROWS]).T
    theta = (
        h
        * c
        * 100
        / k
        * np.array([[float(r[f"nu{j}"]) for j in range(1, 7)] for r in ROWS])
    )
    vib = -theta / (2 * t) - np.log(-np.expm1(-theta / t))
    if level == "classical":
        vib = -np.log(theta / t)
    key = "E_HF_Eh" if level == "HF" else "E_MP2_Eh"
    e = np.array([float(r[key]) for r in ROWS]) * EH
    if level == "printed":
        e = -np.array([262, 264, 231, 271, 263, 251]) * 1000.0
    return np.exp(
        (
            W
            @ np.column_stack(
                (-e / (R * t), 1.5 * np.log(m), np.log(i), -np.log(s), vib.sum(axis=1))
            )
        ).sum(axis=1)
    )


def evaluate(acts, t, level, cs=0, cond="JANAF"):
    mono, dimer = np.array([reference(el, t, cond) for el in ELEMENTS[: len(acts)]]).T
    u = acts * mono
    d = acts**2 * dimer
    elem = u + 2 * d
    mixed = {}
    for (i, j), q in zip(
        STOICH[-3:] + [(0, 3), (1, 3), (2, 3)], list(exchange(t, level)) + [cs] * 3
    ):
        if j >= len(acts):
            continue
        p = q * np.sqrt(d[i] * d[j])
        mixed[ELEMENTS[i] + ELEMENTS[j]] = p
        elem[i] += p
        elem[j] += p
    return elem, u, d, mixed


def inverted(obs, t, level, cond):
    def f(y):
        return np.log(evaluate(np.exp(y), t, level, cond=cond)[0] / obs)

    z = least_squares(f, np.log([0.4, 0.12, 0.35]), gtol=1e-13, ftol=1e-13, xtol=1e-13)
    assert np.max(abs(f(z.x))) < 1e-9
    return np.exp(z.x)


def undoped(models, rows):
    tests = []
    inv = []
    for r in rows[2:]:
        t = float(r["target_K"])
        obs = np.array([r[el] for el in ELEMENTS[:3]])
        idx = obs > 0
        for level in ("none", "MP2", "HF", "classical", "statistical"):
            for cond in ["JANAF", "Dixon"]:
                if idx.all():
                    for source, x in [
                        ("raw", obs),
                        ("rounded", np.array([3.1, 0.4, 10.3])),
                    ]:
                        a = inverted(x, t, level, cond)
                        mu = R * t * np.log(a)
                        act = states("LNK", "F", mu, t)
                        inv.append(
                            dict(
                                source=source,
                                T=t,
                                level=level,
                                cond=cond,
                                **dict(zip(ELEMENTS[:3], a)),
                                g_total=host(0)[:3] @ mu,
                                g_excess=host(0)[:3]
                                @ (mu - R * t * np.log(host(0)[:3])),
                                drive=max(v[0] for v in act.values()),
                            )
                        )
                for tag, m in models.items():
                    a = np.exp(m("LNK", "F", host(0)[:3], t) / (R * t))
                    y, u, d, mix = evaluate(a, t, level, cond=cond)
                    tests.append(
                        dict(
                            model=tag,
                            T=t,
                            level=level,
                            cond=cond,
                            **dict(zip(ELEMENTS[:3], y)),
                            **mix,
                            log_rms=np.sqrt(np.mean(np.log(y[idx] / obs[idx]) ** 2)),
                            factor=np.exp(max(abs(np.log(y[idx] / obs[idx])))),
                        )
                    )
    save(OUT / "host_mix.csv", tests)
    save(OUT / "host_inverse.csv", inv)


def doped(models, rows):
    tests = []
    for t in [885.0, 900.0, 915.0]:
        for tag, m in models.items():
            x = host(ACT)
            a = np.exp(m("LNKC", "F", x, t) / (R * t))
            for level in ["none", "statistical", "MP2", "HF", "classical"]:
                y, _, d, mix = evaluate(a, t, level)
                if level == "none":
                    p = pressure(m, t)
                    assert abs(y[2] - p["K"]) + abs(y[3] - p["Cs"]) < 1e-12
                for r in rows[:2]:
                    cs = r["Cs"]
                    pot = r["K"]
                    q = cs / pot

                    def prop(ck):
                        b = evaluate(a, t, level, ck)[0]
                        return b[-1] / b[-2]

                    w = np.sqrt(d[2] * d[3])
                    target = (y[3] - q * y[2]) / (q - 1.0)
                    # K-Cs only, all other Cs mixed dimers zero.
                    keq = target / w
                    ratio = y[3] / y[2]
                    p2 = prop(2.0)
                    alt = prop(exchange(t)[1])
                    cases = dict(
                        model=tag,
                        T=t,
                        sheet=r["sheet"],
                        level=level,
                        obs=q,
                        ratio=ratio,
                        ratio_stat_Cs=p2,
                        ratio_stress_Cs=alt,
                        LiK=mix["LiK"],
                        NaK=mix["NaK"],
                        K=y[2],
                        Cs=y[3],
                        possible_K_max=pot - y[2],
                        possible_Cs_max=cs - y[3],
                        KCs_pressure=target,
                        KCs_exchange=keq,
                        relative_dG=-R * t * np.log(keq / 2) if keq > 0 else "",
                        common_recovery=pot / (y[2] + target),
                        paired_excess=(y[3] - y[2]) - (cs - pot),
                        KCs_only_ideal_abs=(abs((y[3] - y[2]) - (cs - pot))) / 2,
                    )
                    tests.append(cases)
    save(OUT / "doped_mix.csv", tests)


def pure_limit(rows):
    tests = []
    for t in (885.0, 900.0, 915.0):
        for cond in ("JANAF", "Dixon"):
            v = drives("LNKC", "F", np.zeros(4), t)
            cap = np.exp(-np.array([v[l] for l in "LNKC"]) / (R * t))
            for level in ("none", "statistical", "MP2", "HF"):
                y, _, d, mix = evaluate(cap, t, level, cond=cond)
                for r in rows[:2]:
                    # Include Cs-K at exchange 2, with maximum Cs activity from the Cs monomer.
                    cs_upper = min(cap[-1], r["Cs"] / reference("Cs", t)[0])
                    a = np.r_[cap[:3], cs_upper]
                    kmax = evaluate(a, t, level, 2.0, cond)[0][2]
                    tests.append(
                        dict(
                            sheet=r["sheet"],
                            T=t,
                            cond=cond,
                            level=level,
                            K_obs=r["K"],
                            K_limit=y[2],
                            K_limit_with_Cs=kmax,
                            missing=max(r["K"] - kmax, 0.0),
                            **dict(zip(ELEMENTS, cap)),
                        )
                    )
    save(OUT / "pure_limits.csv", tests)


if __name__ == "__main__":
    models = {**variants(), **catalog()}
    rows = compute()
    co = [
        dict(T=t, level=level, **dict(zip(["LiNa", "LiK", "NaK"], exchange(t, level))))
        for t in (885.0, 900.0, 915.0, 970.0, 1000.0, 1100.0)
        for level in ("none", "statistical", "MP2", "HF", "classical")
    ]
    save(OUT / "gas_exchange.csv", co)
    np.testing.assert_allclose(
        exchange(970.0), [5.1680757, 23.04301, 2.9529289], rtol=1e-7
    )
    doped(models, rows)
    undoped(models, rows)
    pure_limit(rows)
    print("Cs-free 900 K gas exchange", exchange(900.0))
