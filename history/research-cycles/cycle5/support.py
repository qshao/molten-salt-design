"""Supporting-plane test at 524 for all binary-preserving polynomials of bounded degree."""

from bounds import HERE, DATA, Model, CORE, np, ps, save
from scipy.optimize import linprog
from math import factorial


def support():
    rows = []
    witnesses = []
    q = DATA[524]
    s, a = q.s, q.a
    x = np.array(q.x)
    grid = (
        np.array([[u, v, 20 - u - v] for u in range(1, 19) for v in range(1, 20 - u)])
        / 20
    )
    for T in [q.t + 10, q.t + 20]:
        for tag, m in [("core", CORE), ("study38", Model())]:
            mu = m(s, a, x, T)
            costs = np.array([y @ (mu - m(s, a, y, T)) for y in grid])
            for solid in [2500, "collective"]:
                trials = ps.states(s, a, mu, T, solid)
                phase = list(trials)
                D, Y = zip(*trials.values())
                off = np.r_[D, costs]
                unit = np.r_[np.ones(len(D)), np.zeros(len(costs))]
                for degree in range(3, 13):
                    powers = np.array(
                        [
                            (i, j, degree - i - j)
                            for i in range(1, degree - 1)
                            for j in range(1, degree - i)
                        ]
                    )
                    norm = np.array(
                        [
                            factorial(degree) / np.prod([factorial(u) for u in p])
                            for p in powers
                        ]
                    )
                    bx = np.prod(x**powers, axis=1) * norm
                    J = ((1 - degree + powers / x) * bx[:, None]).T
                    B = np.prod(grid[:, None, :] ** powers, axis=2) * norm
                    M = np.vstack([Y @ J, grid @ J - B])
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
                    if z.success:
                        w = z.x
                        assert max(abs(w @ M)) < 1e-7
                        for idx in np.where(w > 0)[0]:
                            pt = Y[idx] if idx < len(D) else grid[idx - len(D)]
                            witnesses.append(
                                dict(
                                    base=tag,
                                    solid=solid,
                                    T=T,
                                    degree=degree,
                                    trial=phase[idx] if idx < len(D) else "liquid",
                                    xN=pt[0],
                                    xK=pt[1],
                                    xR=pt[2],
                                    weight=w[idx],
                                    offset=off[idx],
                                )
                            )
                    rows.append(
                        dict(
                            base=tag,
                            solid=solid,
                            T=T,
                            degree=degree,
                            terms=len(powers),
                            status=z.status,
                            bound_Jmol=-z.fun if z.success else "",
                            residual=max(abs(w @ M)) if z.success else "",
                            excluded=int(z.success and -z.fun > 1e-4),
                        )
                    )
    save(HERE / "results/support.csv", rows)
    save(HERE / "results/support_witness.csv", witnesses)


if __name__ == "__main__":
    support()
