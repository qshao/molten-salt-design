"""Two admissible liquids at indistinguishable input readings. Pure terminals."""

from positive import rows_for_grid, sig, np, linprog, brentq
from basinproof import P, OUT
import json


def extreme(name, L, direction, keep=None, m=160, split=0.583, shift=None, side=None):
    if keep is None:
        keep = {v.id for v in P} - {name}
    goal = next(w for w in P if w.id == name)
    if shift is None:
        shift = {}
    target = goal.x + shift.get(name, 0)
    grid = np.unique(np.round(np.r_[np.linspace(0, 1, m + 1), [v.x for v in P]], 9))
    rows = []
    rhs = []
    k = np.eye(len(grid) + 1)[0]
    for j, h in enumerate(np.diff(grid)):
        k[j + 1] = h
        rows.append(-k.copy())
        rhs.append(6.99999)
    for v in P:
        if v.id not in keep:
            continue
        x = v.x + shift.get(v.id, 0)
        A = rows_for_grid(grid, x)
        for sign in (1, -1):
            g = sig(np.zeros(2), x, v.t + 2 * sign)
            for s in (0, 1):
                if sign < 0 and s != int(v.x > split):
                    continue
                rows.append(sign * A[s])
                rhs.append(-sign * g[s] - 1.0e-8)
    # Both drives positive at one probe imply last melting above 600 everywhere.
    probe = 0.582
    for i in (0, 1):
        rows.append(-rows_for_grid(grid, probe)[i])
        rhs.append(sig(np.zeros(2), probe, 600.0)[i] - 1.0e-7)
    c = (
        -direction
        * rows_for_grid(grid, target)[int(goal.x > 0.583) if side is None else side]
    )
    fit = linprog(
        c,
        A_ub=rows,
        b_ub=rhs,
        bounds=[(-6.99999, None)]
        + [(-L + 1.0e-6, L - 1.0e-6)] * (len(grid) - 1)
        + [(0.0, 0.0)],
        options={
            "primal_feasibility_tolerance": 1.0e-10,
            "dual_feasibility_tolerance": 1.0e-10,
        },
    )
    assert fit.success, fit.message
    partial = rows_for_grid(grid, target) @ fit.x
    T = brentq(lambda t: max(sig(partial, target, t)), 600.0, 1100.0)
    return dict(knots=grid.tolist(), slopes=fit.x[1:-1].tolist(), start=fit.x[0], T=T)


def pair(name, L, keep=None, m=160, split=0.583):
    sides = [extreme(name, L, d, keep, m, split) for d in (-1, 1)]
    print(
        name,
        L,
        *(round(x["T"], 6) for x in sides),
        round(sides[1]["T"] - sides[0]["T"], 6),
    )
    return dict(name=name, L=L, sides=sides)


def run():
    a = [pair(n, L) for n in ("B12", "B11") for L in [17.0, 18.0, 24.0]] + [
        pair("B12", L, m=800) for L in (17.51, 22.22)
    ]
    (OUT / "opponents.json").write_text(json.dumps(a))


if __name__ == "__main__":
    run()
