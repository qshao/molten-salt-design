"""A finite separating witness for unrestricted linear fourth-site factors."""

from bounds import HERE, DATA, Model, CORE, np, ps, save
from lab import R
from scipy.optimize import linprog


def basis(x):
    p = np.prod(x)
    dv = p / x
    dd = p * (1 - np.eye(3)) / np.outer(x, x)
    return [
        (p * y, dv * y + p * v, dd * y + np.outer(dv, v) + np.outer(v, dv))
        for y, v in zip(x, np.eye(3))
    ]


def certificate():
    witnesses = []
    rows = []
    for i in [524, 523, 517, 751]:
        q = DATA[i]
        s, a = q.s, q.a
        x = np.array(q.x)
        T = q.t + 10
        mu = np.array([v + g - v @ x for g, v, h in basis(x)]).T
        for tag, m in [("core", CORE), ("study38", Model())]:
            stable = []
            for u in range(1, 10):
                for v in range(1, 10 - u):
                    z = np.array([u, v, 10 - u - v]) / 10
                    H = m.state(s, a, z, T).h + R * T * np.diag(1 / z)
                    for vec in [
                        np.array([1, -1, 0]),
                        np.array([0, 1, -1]),
                        np.array([1, 0, -1]),
                    ]:
                        # Normalize curvature constraints to the ideal-gas scale R*T.
                        w = vec / np.sqrt((vec**2 / z).sum())
                        stable.append(
                            (
                                str(z) + " " + str(vec),
                                -w @ H @ w,
                                [-w @ h @ w for g, d, h in basis(z)],
                            )
                        )
            for solid in [2500, "collective"]:
                trials = ps.states(s, a, m(s, a, x, T), T, solid)
                hot = [(k, d, y @ mu) for k, (d, y) in trials.items()]
                items = hot + stable
                keys, D, A = zip(*items)
                D = np.array(D)
                A = np.array(A)
                unit = np.array([1.0] * len(hot) + [0.0] * len(stable))
                z = linprog(
                    -D, A_eq=np.vstack([A.T, unit]), b_eq=[0, 0, 0, 1], method="highs"
                )
                if z.status == 2:
                    rows.append(
                        dict(
                            id=i,
                            base=tag,
                            solid=solid,
                            lower_bound_Jmol="",
                            cancel="",
                            excluded=0,
                        )
                    )
                    continue
                assert z.success
                dual = z.x
                assert max(abs(dual @ A)) < 1e-8
                for k, d, row, w in zip(keys, D, A, dual):
                    if w > 0:
                        witnesses.append(
                            dict(
                                id=i,
                                base=tag,
                                solid=solid,
                                trial=k,
                                weight=w,
                                offset=d,
                                L=row[0],
                                M=row[1],
                                H=row[2],
                            )
                        )
                rows.append(
                    dict(
                        id=i,
                        base=tag,
                        solid=solid,
                        lower_bound_Jmol=dual @ D,
                        cancel=max(abs(dual @ A)),
                        excluded=int(dual @ D > 0),
                    )
                )
    save(HERE / "results/certificate.csv", rows)
    save(HERE / "results/witnesses.csv", witnesses)


if __name__ == "__main__":
    certificate()
