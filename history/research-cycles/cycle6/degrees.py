from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cycle5"))
from bounds import DATA, Model, CORE, ps, save, np
from lab import R
from scipy.optimize import linprog
from math import factorial


def certificate():
    q = DATA[524]
    s, a = q.s, q.a
    x = np.array(q.x)
    grid = (
        np.array([[u, v, 20 - u - v] for u in range(1, 19) for v in range(1, 20 - u)])
        / 20
    )
    vectors = np.array(
        [[1, 0, -1], [1, -1, 0], [0, 1, -1], [1, 1, -2], [1, -2, 1], [-2, 1, 1]]
    )
    Z = np.repeat(grid, len(vectors), axis=0)
    V = np.tile(vectors, (len(grid), 1))
    V = V / np.sqrt((V**2 / Z).sum(axis=1))[:, None]
    rows = []
    witness = []
    for T in [q.t + 10, q.t + 20]:
        for tag, m in [("core", CORE), ("study38", Model())]:
            mu = m(s, a, x, T)
            H = np.repeat(
                np.array([m.state(s, a, z, T).h for z in grid]), len(vectors), axis=0
            )
            stable = -R * T - np.einsum("ij,ijk,ik->i", V, H, V)
            for degree in range(3, 11):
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
                D = V / Z
                curv = (
                    -np.prod(Z[:, None, :] ** powers, axis=2)
                    * norm
                    * ((D @ powers.T) ** 2 - (D**2) @ powers.T)
                )
                for solid in [2500, "collective"]:
                    trials = ps.states(s, a, mu, T, solid)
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
    save(HERE / "results/degrees.csv", rows)
    save(HERE / "results/degree_witness.csv", witness)


if __name__ == "__main__":
    certificate()
