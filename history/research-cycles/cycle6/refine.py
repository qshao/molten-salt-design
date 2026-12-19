"""Refine degree-six witnesses by increasing the resolution of trial states."""

from degrees import HERE, DATA, Model, CORE, ps, save, np, R, linprog, factorial


def refine(m, tag, T, solid, degree, step=40):
    q = DATA[524]
    s, a = q.s, q.a
    x = np.array(q.x)
    grid = (
        np.array(
            [
                [u, v, step - u - v]
                for u in range(1, step - 1)
                for v in range(1, step - u)
            ]
        )
        / step
    )
    theta = np.arange(24) * np.pi / 24
    vectors = np.stack(
        [np.cos(theta), np.sin(theta), -np.cos(theta) - np.sin(theta)], 1
    )
    Z = np.repeat(grid, len(vectors), axis=0)
    V = np.tile(vectors, (len(grid), 1))
    V = V / np.sqrt((V**2 / Z).sum(axis=1))[:, None]
    mu = m(s, a, x, T)
    H = np.repeat(np.array([m.state(s, a, z, T).h for z in grid]), len(vectors), axis=0)
    stable = -R * T - np.einsum("ij,ijk,ik->i", V, H, V)
    powers = np.array(
        [
            (i, j, degree - i - j)
            for i in range(1, degree - 1)
            for j in range(1, degree - i)
        ]
    )
    norm = np.array(
        [factorial(degree) / np.prod([factorial(u) for u in p]) for p in powers]
    )
    bx = np.prod(x**powers, axis=1) * norm
    J = ((1 - degree + powers / x) * bx[:, None]).T
    D = V / Z
    curv = (
        -np.prod(Z[:, None, :] ** powers, axis=2)
        * norm
        * ((D @ powers.T) ** 2 - (D**2) @ powers.T)
    )
    trials = ps.states(s, a, mu, T, solid)
    # Include *fixed* K/Rb solid compositions over the full interval.
    order = 16 * R * np.log(1.5) * (T - 1098) if solid == "collective" else 0
    for y in np.arange(1, 200) / 200:
        z = y * (1 - y)
        d = (
            (1 - y) * trials["K"][0]
            + y * trials["R"][0]
            - R * T * ((1 - y) * np.log1p(-y) + y * np.log(y))
            - z * (2500 + order * z)
        )
        trials[f"KR_{y:.3f}"] = d, np.array([0.0, 1 - y, y])
    phase = list(trials)
    d, Y = zip(*trials.values())
    off = np.r_[d, stable]
    unit = np.r_[np.ones(len(d)), np.zeros(len(stable))]
    M = np.vstack([Y @ J, curv])
    M = M / np.max(abs(M), axis=0)
    z = linprog(
        -off,
        A_eq=np.vstack([M.T, unit]),
        b_eq=np.r_[np.zeros(len(powers)), 1],
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    witness = []
    if z.success:
        w = z.x
        assert max(abs(w @ M)) < 1e-7 and min(w) > -1e-9
        for idx in np.where(w > 0)[0]:
            pt = Y[idx] if idx < len(d) else Z[idx - len(d)]
            v = np.zeros(3) if idx < len(d) else V[idx - len(d)]
            witness.append(
                dict(
                    base=tag,
                    solid=solid,
                    T=T,
                    degree=degree,
                    trial=phase[idx] if idx < len(d) else "curvature",
                    xN=pt[0],
                    xK=pt[1],
                    xR=pt[2],
                    vN=v[0],
                    vK=v[1],
                    vR=v[2],
                    weight=w[idx],
                    offset=off[idx],
                )
            )
    return dict(
        base=tag,
        solid=solid,
        T=T,
        degree=degree,
        terms=len(powers),
        status=z.status,
        bound_Jmol=-z.fun if z.success else "",
        residual=max(abs(w @ M)) if z.success else "",
        excluded=int(z.success and -z.fun > 1e-4),
    ), witness


if __name__ == "__main__":
    rows = []
    w = []
    for T in [904.15, 914.15]:
        for m, tag in [(Model(), "study38"), (CORE, "core")]:
            for solid in [2500, "collective"]:
                for degree in [5, 6, 7]:
                    r, y = refine(m, tag, T, solid, degree)
                    print(tag, T, solid, degree, r["bound_Jmol"], flush=True)
                    rows.append(r)
                    w += y
    save(HERE / "results/refined.csv", rows)
    save(HERE / "results/refined_witness.csv", w)
