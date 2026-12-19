"""Lower bound the entire liquid simplex against a specified plane.

At fixed composition, the binary exchange with linear pair-ratio terms
preserves an explicit fraction of pair relative entropy. A separate remainder
bound for ternary exchange allows the test plane to be checked globally.
"""

import numpy as np
from scipy.special import rel_entr
from context42 import OUT, read, save, R
from network42 import NET, maps
from certify42 import SPLIT, vec


def constant(name, t):
    law = NET[name]
    _, _, _, co, _ = maps("LNK", law.kind, law.tri)
    costs = np.zeros(3)
    for z, ((i, j), (_, a, B, D, _)) in enumerate(zip([(0, 1), (0, 2), (1, 2)], co)):
        b = B[0] + t * B[1]
        # On the coordinates x_i,x_j with v fixed, B has coefficients
        # b_i and b_j, i.e. the two nonzero coefficients in original pairs.
        d = np.ptp([0.0, b[i], b[j]]) / 4
        costs[i] += d
        costs[j] += d
    return R * t - max(costs)


def plane(name, t, d, x):
    st, z, r, V = NET[name].solve("LNK", x, t)
    err = 3 * np.max(np.abs(r))  # sum |delta v| <= 1
    mu = st.mu(x) + R * t * np.log(x) - d
    return mu, err


def cover(name, t, d, tol=0.005):
    lower = constant(name, t)
    assert lower > 0
    b = 8700.0 if NET[name].tri else 0.0
    share = 0.25 if b else 0.0
    alpha = 5 * R * t - 3 * (1 - share) * lower
    beta = b * b / (96 * share * lower) if b else 0.0
    active = np.eye(3)[None, :, :]
    count = 0
    sol = np.inf
    best = np.inf
    largest = 0
    for depth in range(26):
        x = active.mean(axis=1)
        # binary64 error guard independent of the stationarity allowance
        p = [plane(name, t, d, y) for y in x]
        v = np.array([y[0] for y in p])
        err = np.array([y[1] for y in p])
        largest = max(largest, err.max())
        values = (v * x).sum(1)
        rhs = (active * v[:, None, :]).sum(2) - alpha * rel_entr(
            active, x[:, None, :]
        ).sum(2)
        rhs -= beta * (active[:, :, 0] - x[:, None, 0]) ** 2
        lbs = rhs.min(1) - err - 2.0e-6
        count += len(x)
        best = min(best, min(values))
        if best < -tol:
            raise ArithmeticError((name, t, best))
        done = lbs >= -tol
        if done.any():
            sol = min(sol, lbs[done].min())
        if done.all():
            return dict(
                guard=tol,
                curv_J=lower,
                alpha=alpha,
                beta=beta,
                minimum=sol,
                sample=best,
                depth=depth,
                total=count,
                err=largest,
            )
        active = (SPLIT[:, None, :, :] @ active[~done]).reshape(-1, 3, 3)
    raise ArithmeticError((name, t, sol, best, largest))


def task(q):
    name = q["name"]
    t = float(q["t"])
    W = int(q["W"])
    x = vec(q["x"])
    x /= x.sum()
    mu = NET[name]("LNK", "Cl", x, t)
    z = cover(name, t, mu)
    print(name, W, t, z["total"], z["depth"], flush=True)
    return dict(model=name, W=W, t=t, case=q["case"], **z)


def main():
    import multiprocessing as mp

    cases = [
        q
        for q in read(OUT / "shared_reactions.csv")
        if q["name"] in ["full1", "odd1", "full0", "freeze1", "thermal1"]
    ]
    with mp.Pool(4) as pool:
        rows = pool.map(task, cases, chunksize=1)
    save(OUT / "liquid_bounds.csv", rows)


if __name__ == "__main__":
    main()
