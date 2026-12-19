"""Composition versus thermal response at fixed trial crystal composition."""

from pathlib import Path
import sys

HERE10 = Path(__file__).resolve().parent
ROOT = HERE10.parent
sys.path.insert(0, str(ROOT / "cycle7"))
from common import DATA, ps, save, read, R, np, tangent, Model
from itertools import combinations, product
from scipy.integrate import quad

OUT = HERE10 / "results"
PAIRS = [
    (i, j) if DATA[i].t < DATA[j].t else (j, i)
    for i, j in combinations([15, *range(749, 755)], 2)
    if abs(DATA[i].t - DATA[j].t) > 20
]


def phase_vertices():
    # Endpoints of all allowed solids in NaF-KF-CsF. Penalty in J/mol.
    return [
        ("N", "N", np.array([1, 0, 0]), 0),
        ("K", "K", np.array([0, 1, 0]), 0),
        ("C", "C", np.array([0, 0, 1]), 0),
        ("NK", "NKcap", np.array([0.05, 0.95, 0]), 24770 * 0.05),
        ("KC", "KCcap", np.array([0, 0.25, 0.75]), 10448 * 0.25),
    ]


def offsets(model, x, t):
    return (
        np.array(
            [ps.states("NKC", "F", model("NKC", "F", x, t), t)[s][0] for s in "NKC"]
        )
        / t
    )


def factor(x, y, w):
    v = y - x
    ratio = np.log1p(v / x)
    J = ratio @ v
    I = (w * w) @ np.divide(ratio, v, out=1 / x, where=v != 0) - 1
    return (np.sqrt(max(I, 0) * J) + w @ ratio) / 2


def contrast(name, m, i, j, x, y, L, U):
    yl = offsets(m, x, L)
    yu = offsets(m, x, U)
    hot = offsets(m, y, U)
    ds = 1 / L - 1 / U
    rows = []
    for phase, label, w, b in phase_vertices():
        C = w @ (hot - yu)
        Q = w @ (yl - yu) - ds * b
        F = factor(x, y, w)
        rows.append(
            dict(
                model=name,
                i=i,
                j=j,
                L=L,
                U=U,
                phase=phase,
                vertex=label,
                C=C,
                Q=Q,
                gap=Q - C,
                dH_kJ=Q / ds / 1000,
                F=F,
                kJ_per_unit_M=F * R / ds / 1000,
                M_required=max(0, Q) / (R * F)
                if F > 1e-12
                else (np.inf if Q >= 0 else 0),
            )
        )
    return rows


def nominal():
    rows = []
    paths = []
    events = []
    for name, m in ps.controls().items():
        for i, j in PAIRS:
            a, b = DATA[i], DATA[j]
            L = a.t + 10
            U = b.t - 10
            x = np.array(a.x)
            y = np.array(b.x)
            r = contrast(name, m, i, j, x, y, L, U)
            rows.extend(r)
            curv = []
            for h in np.linspace(0, 1, 81):
                z = x + h * (y - x)
                V = tangent(z)
                curv.extend(
                    1
                    + np.linalg.eigvalsh(V.T @ m.state("NKC", "F", z, U).h @ V)
                    / (R * U)
                )
            paths.append(
                dict(
                    model=name,
                    i=i,
                    j=j,
                    contrast_K=b.t - a.t,
                    required_K=U - L,
                    min_gap=min(p["gap"] for p in r),
                    min_required_M=min(p["M_required"] for p in r),
                    min_sample=min(curv),
                    max_sample=max(curv),
                    min_enthalpy_kJ=min(p["dH_kJ"] for p in r),
                    condition="excluded" if min(p["gap"] for p in r) >= 0 else "open",
                )
            )
            for k, t, z, side in [
                (i, L, x, "must_melt"),
                (j, U, y, "must_precipitate"),
            ]:
                sts = ps.states("NKC", "F", m("NKC", "F", z, t), t)
                for phase, (d, w) in sts.items():
                    # Verify interpolation including the solution entropy at optimal w.
                    cost = (
                        24770 * w[0]
                        if phase == "NK"
                        else 10448 * w[1]
                        if phase == "KC"
                        else 0
                    )
                    calc = (
                        t * w @ offsets(m, z, t)
                        - cost
                        - R * t * w[w > 0] @ np.log(w[w > 0])
                    )
                    assert abs(calc - d) < 1e-6
                    events.append(
                        dict(
                            model=name,
                            i=i,
                            j=j,
                            id=k,
                            side=side,
                            T=t,
                            phase=phase,
                            drive=d,
                            composition=" ".join(map(str, w)),
                        )
                    )
    save(OUT / "vertices.csv", rows)
    save(OUT / "paths.csv", paths)
    save(OUT / "equilibria.csv", events)


def stress():
    # Enclose F on a composition box without assuming independent shifts are observed.
    rows = []
    samples = []
    x0, y0 = [np.array(DATA[i].x) for i in [15, 751]]
    for px, dx in product([0, 2, 4], [0, 0.005]):
        dr = 0.0005 if px else 0.0
        L = 861.2
        U = DATA[751].t - 10 - px * 500 / 408
        xs = [
            x0 + dx * np.array([p, q, -p - q])
            for p, q in product([-1, 0, 1], repeat=2)
            if abs(p + q) <= 1
        ]
        ys = [
            np.array([z, (1 - z) * r / (1 + r), (1 - z) / (1 + r)])
            for z, r in product(
                [y0[0] - px / 460.5, y0[0] + px / 460.5], [0.382 - dr, 0.382 + dr]
            )
        ]
        lo = np.min(xs, axis=0)
        hi = np.max(xs, axis=0)
        a = np.min(ys, axis=0)
        b = np.max(ys, axis=0)
        J = np.maximum((b - lo) * np.log(b / lo), (hi - a) * np.log(hi / a)).sum()
        caps = []
        for k in range(3):
            h = np.log(a[k] / lo[k]) / (a[k] - lo[k]) if a[k] != lo[k] else 1 / a[k]
            caps.append((np.sqrt(max(h - 1, 0) * J) + np.log(b[k] / lo[k])) / 2)
        unit = R * max(caps) / (1 / L - 1 / U) / 1000
        rows.append(
            dict(
                px=px,
                feed_shift=dx,
                L=L,
                U=U,
                F_N=caps[0],
                F_K=caps[1],
                F_C=caps[2],
                max_kJ_per_M=unit,
                M_if_20kJ=20 / unit,
            )
        )
        for name, m in ps.controls().items():
            r = [
                p
                for x in xs
                for y in ys
                for p in contrast(name, m, 15, 751, x, y, L, U)
            ]
            assert max(p["F"] for p in r) <= max(caps) + 1e-9
            samples.append(
                dict(
                    px=px,
                    feed_shift=dx,
                    model=name,
                    min_gap=min(p["gap"] for p in r),
                    min_required_M=min(p["M_required"] for p in r),
                    min_H_kJ=min(p["dH_kJ"] for p in r),
                )
            )
    save(OUT / "uncertainty.csv", rows)
    save(OUT / "sampled.csv", samples)


def rb():
    rows = []
    original = {
        (int(r["id"]), r["solid"]): r
        for r in read(ROOT / "cycle1/results/endpoint40.csv")
    }
    for name, m in ps.controls().items():
        for i in [517, 523, 524, 108, 120]:
            q = DATA[i]
            x = np.array(q.x)
            for W in [2500, "collective"] if i in (517, 523, 524) else [2500]:
                label = "baseline" if W == 2500 else W

                def states(t):
                    return ps.states(q.s, q.a, m(q.s, q.a, x, t), t, W)

                from scipy.optimize import brentq

                T = brentq(lambda t: max(d for d, w in states(t).values()), 450, 1550)
                old = original.get((i, label)) if name == "study38" else None
                if old:
                    assert abs(T - float(old["liquidus"])) < 1e-5
                for extra in [0, q.width] if np.isfinite(q.width) else [0]:
                    for sign in [-1, 1]:
                        t = q.t + sign * (10 + extra)
                        e = states(t)
                        lead = max(e, key=lambda k: e[k][0])
                        for phase, (d, w) in e.items():
                            rows.append(
                                dict(
                                    model=name,
                                    id=i,
                                    solid=label,
                                    extra_width_K=extra,
                                    side=sign,
                                    T=t,
                                    phase=phase,
                                    leader=int(phase == lead),
                                    drive=d,
                                    composition=" ".join(map(str, w)),
                                    last_K=T,
                                    last_error=T - q.t,
                                    earlier_onset_error=old["first_error"]
                                    if old
                                    else "",
                                )
                            )
    save(OUT / "independent_events.csv", rows)


if __name__ == "__main__":
    nominal()
    stress()
    rb()
