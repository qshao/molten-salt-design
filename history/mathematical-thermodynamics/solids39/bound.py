"""Lower-bound every permitted solid and exhibit an admissible liquid competitor."""

import numpy as np
from scipy.special import xlogy
from equilibrium import DATA, MODEL, R, drives, save, fmt


def pure(s, x, t):
    d = drives(s, "F", MODEL(s, "F", x, t), t)
    return np.array([d[k] for k in s])


def run():
    feed = DATA[523]
    b = np.array(feed.x)
    t = feed.t - feed.width
    bulk = b @ pure("LKR", b, t)
    d = drives("LKR", "F", np.zeros(3), t)
    lr = d["L"] + d["R"] - 2 * d["LR"]
    assert abs(b.sum() - 1) < 1e-12 and feed.s == "LKR"
    grid = np.linspace(0, 1, 101)
    Y = np.c_[1 - grid, grid]
    e = xlogy(Y, Y).sum(axis=1)
    summaries = []
    proof = []
    inputs = []
    ids = list(range(450, 459))
    for tol in [10, 20, 30, 40]:
        curves = []
        for i in ids:
            q = DATA[i]
            assert q.s == "KR" and q.a == "F"
            h = q.t + tol
            mu = pure("KR", np.array(q.x), h)
            curves.append(Y @ mu + R * (t - h) * e)
            inputs.append(
                dict(tol=tol, id=i, T=q.t, x=fmt(q.x), hot=h, K=mu[0], Rb=mu[1])
            )
        cuts = np.minimum(np.array(curves)[:, :-1], np.array(curves)[:, 1:])
        for mode, keep in [("all", ids), ("four", [451, 453, 455, 457])] + [
            ("omit" + str(i), [j for j in ids if i != j]) for i in ids
        ]:
            used = cuts[[ids.index(i) for i in keep]]
            floor = used.max(0)
            anchors = np.array(keep)[used.argmax(0)]
            if mode == "all":
                for j, f in enumerate(floor):
                    proof.append(
                        dict(
                            tol=tol,
                            left=grid[j],
                            right=grid[j + 1],
                            id=anchors[j],
                            floor=f,
                        )
                    )
            cap = min(0.0, lr, min(floor))
            summaries.append(
                dict(
                    mode=mode,
                    tol=tol,
                    T=t,
                    kr_min=min(floor),
                    lr_per_Rb=lr,
                    dry_min_per_KRb=cap,
                    dry_min=(1 - b[0]) * cap,
                    liquid=bulk,
                    bulk_gap=(1 - b[0]) * cap - bulk,
                    entropy_min=(cap - bulk / (1 - b[0]))
                    / max(DATA[i].t + tol - t for i in keep),
                )
            )
    save("bound", summaries)
    save("planes", inputs)
    save("intervals", proof)
    assert all(r["bulk_gap"] > 0 for r in summaries if r["tol"] == 10)


if __name__ == "__main__":
    run()
