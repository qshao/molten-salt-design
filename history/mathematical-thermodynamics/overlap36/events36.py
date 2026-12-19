"""Independent tests at hypothesized invariant contacts and lower liquidus points.

Temperature in kelvin, phases are represented per salt formula unit.
"""

from itertools import product
import numpy as np
from scipy.optimize import root
from scipy.special import softmax
from ladder35 import save, read, CODE
from experiment36 import SAMPLES
from solids36 import liquid, costs, compound, solutions, solid_max, HENRY, point
from multi36 import POOL, host

TAGS = [
    ("F", "LNK", "primary", "L LN NK", "OR3.8"),
    ("F", "LNC", "light", "L LN LC", "D6_38b"),
    ("F", "LNC", "heavy", "LN C LC", "D6_38a"),
    ("F", "LKC", "light", "L K LC", "D7_55a"),
    ("F", "LKC", "heavy", "K KC LC", "D7_55b"),
    ("F", "NKC", "primary", "N NK KC", "D8_56"),
    ("F", CODE, "light", "L LN NK LC", ""),
    ("F", CODE, "heavy", "LN NK KC LC", ""),
    ("Cl", "LKC", "light", "L KC LC", "CALPHAD2016"),
    ("Cl", "LKC", "heavy", "C KC LC", ""),
]


def locate(src):
    if not src:
        return None
    if src == "CALPHAD2016":
        return np.array(SAMPLES[17].x), SAMPLES[17].t, "eutectic"
    row = next(q for q in read("ternary", "inputs") if q["source"] == src)
    return np.array([float(row[c]) for c in "abc"]), float(row["T"]), row["event"]


def solids(s, a, mu, t, kind="table", mode="mixed"):
    """All activities needed for simultaneous precipitation."""
    v, shift = costs(s, a, t, kind)
    r = mu + v
    identity = np.eye(len(s))
    out = {c: (r[i] + (shift if c == "C" else 0), identity[i]) for i, c in enumerate(s)}
    for pair in ("LN", "NK", "KC"):
        if not set(pair) <= set(s):
            continue
        if a == "Cl":
            solute, h, b = solutions(pair, t)
            solvent = pair.replace(solute, "")
            p, q = s.index(solvent), s.index(solute)
            val, u = solid_max(r[p], r[q], t, h, b)
        else:
            solute, h, cap = HENRY[pair]
            solvent = pair.replace(solute, "")
            p, q = s.index(solvent), s.index(solute)
            val, u = solid_max(
                r[p], r[q] - h, t, 0.0, 0.0, 1 if mode == "unlimited" else cap
            )
        out[pair] = (val, identity[p] * (1 - u) + identity[q] * u)
    if set("LC") <= set(s):
        z, h = compound(a, t, mode)
        y = identity[s.index("L")] * z + identity[s.index("C")] * (1 - z)
        out["LC"] = (mu @ y - h, y)
    return out


def coords(x, t):
    return np.r_[np.log(x[:-1] / x[-1]), t / 1000]


def decode(z):
    return softmax(np.r_[z[:-1], 0.0]), z[-1] * 1000


def tie(spec, law, kind="table", mode="mixed"):
    a, s, branch, st, source = spec
    tags = st.split()
    ref = locate(source)
    if ref:
        x0, t0 = ref[:2]
    elif a == "Cl":
        x0, t0 = np.array([0.29, 0.22, 0.49]), 565.0
    else:
        x0, t0 = (
            (
                np.array([0.43, 0.06, 0.23, 0.28])
                if branch == "light"
                else np.array([0.37, 0.06, 0.21, 0.36])
            ),
            665.0,
        )

    def phases(r):
        x, t = decode(r)
        if t < 280 or t > 1600 or x.min() < 1.0e-9:
            return None
        return solids(s, a, liquid(law, s, a, x, t), t, kind, mode)

    def func(r):
        v = phases(r)
        if v is None:
            return 1.0e6 * (r - seed) + 1.0e4
        return np.array([v[k][0] for k in tags])

    seed = coords(x0, t0)
    sol = root(func, seed, tol=1.0e-10)
    x, t = decode(sol.x)
    v = phases(sol.x)
    if v is None or np.linalg.norm(func(sol.x), np.inf) > 1.0e-4:
        return "unresolved", None
    r = np.array([v[k][1] for k in tags])
    if np.linalg.cond(r) > 1.0e7:
        return "dependent", None
    phi = np.linalg.solve(r.T, x)
    typ = "eutectic" if phi.min() > 0 else "peritectic"
    other = max(
        ((u[0], k) for k, u in v.items() if k not in tags), default=(-np.inf, "")
    )
    status = "ok" if other[0] <= 1.0e-4 else "preempted"
    return status, (x, t, r, phi, typ, *other)


def runs():
    data = []
    sets = []
    sol = []
    for label, law in POOL.items():
        for kind, mode in [
            ("table", "mixed"),
            ("delta", "mixed"),
            ("janaf", "mixed"),
            ("table", "unlimited"),
            ("table", "printed"),
        ]:
            for spec in TAGS:
                a, s, branch, st, source = spec
                if mode == "printed" and a != "Cl" or mode == "unlimited" and a != "F":
                    continue
                status, q = tie(spec, law, kind, mode)
                info = [label, kind, mode, s, a, branch, source, st, status]
                if q is None:
                    data.append(info + [""] * 16)
                    continue
                x, t, r, phi, typ, err, other = q
                ref = locate(source)
                y, tr, w = ref if ref else (np.full(len(s), np.nan), np.nan, "")
                dx = abs(x - y).max()
                calc = point(s, a, y, law, kind, mode)[0] if ref else np.nan
                row = info + [
                    typ,
                    w,
                    t,
                    tr,
                    t - tr,
                    dx,
                    calc,
                    calc - tr,
                    phi.min(),
                    other,
                    err,
                    *[x[s.index(c)] if c in s else 0 for c in CODE],
                    np.linalg.cond(r),
                ]
                data.append(row)
                for k, b, f in zip(st.split(), r, phi):
                    sol.append(
                        info
                        + [
                            typ,
                            t,
                            k,
                            f,
                            *[b[s.index(c)] if c in s else 0 for c in CODE],
                        ]
                    )
                if s == CODE:
                    for c in [0.01, 0.03, 0.05, 0.10]:
                        b = np.linalg.solve(r.T, host(c))
                        sets.append(
                            info
                            + [
                                typ,
                                t,
                                c,
                                *b,
                                b.min(),
                                int(status == "ok" and b.min() >= 0),
                            ]
                        )
    keys = "law standard mode system anion branch ref solids status "
    save(
        "ties",
        keys
        + "reaction reported T Tobs dT max_dx Tfixed dfixed least_weight other drive Li Na K Cs condition",
        data,
    )
    save("tie_phases", keys + "reaction T phase fraction Li Na K Cs", sol)
    save("tie_hosts", keys + "reaction T xCs f1 f2 f3 f4 min_fraction inside", sets)


def supported(s, a, t, tags, kind="table", mode="mixed"):
    """Find a liquid chemical potential vector required by the chosen solids.
    No liquid expression is used in solving these equations."""
    names = tags.split()
    df, _ = costs(s, a, t, kind)

    def fun(mu):
        v = solids(s, a, mu, t, kind, mode)
        return np.array([v[k][0] for k in names])

    def jac(mu):
        v = solids(s, a, mu, t, kind, mode)
        return np.array([v[k][1] for k in names])

    q = root(fun, -df, jac=jac, tol=1.0e-10)
    if np.max(abs(fun(q.x))) > 1.0e-4 or np.linalg.cond(jac(q.x)) > 1.0e6:
        return None
    v = solids(s, a, q.x, t, kind, mode)
    other = max(z[0] for z in v.values())
    return q.x, jac(q.x), other


def degree(x, dm):
    """Minimum total degree of an any-sign-chosen-once sum of face-zero monomials.

    dm is the required correction to the mixing potentials. The test is local
    in composition and temperature, and so is strictly necessary, not global.
    """
    gap = x @ dm
    if abs(gap) < 1.0e-7:
        return gap, None, None
    low = 1 + 1 / x - dm / gap
    return gap, np.max(low), int(max(len(x), np.ceil(np.max(low) - 1.0e-9)))


def lower_degree():
    tab = []
    vary = []
    for spec in TAGS:
        a, s, branch, tags, src = spec
        ref = locate(src)
        if ref is None:
            continue
        x, t0, obs = ref
        for kind in ["table", "janaf", "delta"]:
            for mode in (
                ["mixed", "printed", "rebuild", "rebuild_print"]
                if a == "Cl"
                else ["mixed", "unlimited"]
            ):
                for dt in (
                    [0]
                    if mode != "mixed" or kind != "table"
                    else [-10, -5, -2, 0, 2, 5, 10]
                ):
                    t = t0 + dt
                    result = supported(s, a, t, tags, kind, mode)
                    if result is None:
                        continue
                    target, V, extra = result
                    weights = np.linalg.solve(V.T, x)
                    typ = "eutectic" if weights.min() > 0 else "peritectic"
                    ok = extra < 1.0e-4 and typ == obs
                    for name, law in POOL.items():
                        dm = target - liquid(law, s, a, x, t)
                        gap, bound, d = degree(x, dm)
                        tab.append(
                            [
                                name,
                                s,
                                a,
                                branch,
                                src,
                                tags,
                                kind,
                                mode,
                                dt,
                                t,
                                obs,
                                typ,
                                weights.min(),
                                extra,
                                int(ok),
                                *target,
                                *dm,
                                gap,
                                bound,
                                d,
                            ]
                        )
                        if (
                            name == "S"
                            and dt == 0
                            and kind == "table"
                            and mode == "mixed"
                        ):
                            for span in [0.0005, 0.005, 0.01, 0.02, 0.03]:
                                z = []
                                for i, j in product(range(-8, 9), repeat=2):
                                    if abs(i + j) > 8:
                                        continue
                                    xx = x + span * np.array([i, j, -i - j]) / 8
                                    if np.min(xx) <= 0:
                                        continue
                                    delta = target - liquid(law, s, a, xx, t)
                                    g, h, n = degree(xx, delta)
                                    z.append([g, h, n, *xx])
                                rr = np.array(z)
                                y = rr[:, 2].argmin()
                                vary.append(
                                    [
                                        s,
                                        a,
                                        src,
                                        span,
                                        len(z),
                                        int(ok),
                                        rr[:, 0].min(),
                                        rr[:, 0].max(),
                                        rr[:, 2].min(),
                                        np.median(rr[:, 2]),
                                        rr[:, 2].max(),
                                        *rr[y, 3:],
                                    ]
                                )
    save(
        "degree",
        "law system anion branch source solids standard mode dt T reported reaction least_weight extra viable target1 target2 target3 dm1 dm2 dm3 dG bound degree",
        tab,
    )
    save(
        "degree_grid",
        "system anion source span samples center_viable gmin gmax nmin median nmax x1 x2 x3",
        vary,
    )


def two_phase(s, law, a="Cl"):
    # Two binary solid solutions sharing one cation. At a stationary liquidus
    # trough the liquid lies in the segment of the two coexisting solids.
    tags = ["LN", "NK"] if s == "LNK" else ["NK", "KC"]
    ref = next(q for q in SAMPLES if q.id == s + a)

    def system(r, report=False):
        x, t = decode(r)
        if t < 280 or t > 1550 or np.min(x) < 1.0e-7:
            return r * 1.0e6
        v = solids(s, a, liquid(law, s, a, x, t), t)
        d = np.array([v[k][0] for k in tags])
        y1, y2 = [v[k][1] for k in tags]
        u = y2 - y1
        w = (x - y1) @ u / (u @ u)
        if report:
            others = max(v[k][0] for k in v if k not in tags)
            return x, t, 1 - w, others, y1, y2
        return np.r_[d, np.linalg.det(np.stack([x, y1, y2])) * 1.0e3 / x[1]]

    sol = root(system, coords(ref.x, ref.t), tol=1.0e-10)
    if np.max(abs(system(sol.x))) > 1.0e-4:
        return None
    x, t, w, extra, y1, y2 = system(sol.x, True)
    return x, t, w, extra, y1, y2


def chloride():
    out = []
    for name, law in POOL.items():
        for s in ["LNK", "NKC"]:
            ref = next(q for q in SAMPLES if q.id == s + "Cl")
            q = two_phase(s, law)
            if q is None:
                out.append([name, s, "unresolved"] + [""] * 16)
                continue
            x, t, w, e, y, z = q
            status = "ok" if 0 < w < 1 and e <= 1.0e-4 else "invalid"
            # Sample the trough direction and transverse directions.
            dx = np.stack(
                [
                    np.cos(np.linspace(0, 2 * np.pi, 100, endpoint=False)),
                    np.sin(np.linspace(0, 2 * np.pi, 100, endpoint=False)),
                ],
                axis=1,
            )
            d = np.column_stack((dx, -dx.sum(1)))
            vals = [
                point(s, "Cl", x + min(1.0e-3, 0.25 * min(x)) * v, law)[0] for v in d
            ]
            out.append(
                [
                    name,
                    s,
                    status,
                    ref.t,
                    t,
                    t - ref.t,
                    max(abs(x - ref.x)),
                    w,
                    e,
                    min(vals) - t,
                    *x,
                    *y,
                    *z,
                ]
            )
    save(
        "two_phase",
        "law system status Tref T dT dx first_weight other min_diff x1 x2 x3 a1 a2 a3 b1 b2 b3",
        out,
    )


if __name__ == "__main__":
    runs()
    lower_degree()
    chloride()
