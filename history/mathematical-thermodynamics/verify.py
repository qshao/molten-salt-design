"""Read-only identifiability calculation. Run with Python, SymPy, NumPy and SciPy."""
import csv
import hashlib
from pathlib import Path

import numpy as np
import sympy as s
from scipy.optimize import linprog

data = Path(__file__).resolve().parents[1] / "project-a-electrolytes/data/processed/observations.csv"
assert hashlib.sha256(data.read_bytes()).hexdigest() == "7745643fb889ffbc5fc3f036e3f7bb6658470a074c304f36e0952166ca20ff2e"
with data.open(newline="") as file:
    rows = [r for r in csv.DictReader(file) if r["split_id"] == "ternary_primary_holdout"]
assert len(rows) == 28
R = s.Rational
points, scales = [], []
for row in rows:
    assert (row["salt_1"], row["salt_2"]) == ("MgCl2", "MgSO4")
    points.append((3*R(row["molality_salt_1_mol_kg"]), 4*R(row["molality_salt_2_mol_kg"])))
    u, a = R(row["aw_uncertainty"]), R(row["aw_observed"])
    assert 0 < u < a and a == R(row["aw_measured"])
    scales.append(u/(a+u))  # conservative symmetric scale in ln(a), never a sigma

ratios = [R(1,5), R(1,2), R(4,5)]
print("Exact on-ray counts", [sum(1 for x,y in points if x/(x+y)==r) for r in ratios])
target = (R(21,10), R(39,10))
# An interior point of a triangle of measured compositions.
from itertools import combinations
for tri in combinations(points, 3):
    B = s.Matrix([[x,y,1] for x,y in tri]).T
    if B.det() == 0:
        continue
    weights = B.inv()*s.Matrix([*target,1])
    if min(weights) > 0:
        print("Interior certificate", tri, list(weights))
        break
else:
    raise AssertionError("No interior certificate")

def basis(x, y, degree):
    return [(x/6)**i*(y/6)**(d-i) for d in range(2,degree+1) for i in range(1,d)]

def certified_extreme(A, c):
    """Maximize c v subject to |A v| <= 1, recovering an exact rational dual."""
    M, t = np.array(A, dtype=float), np.array(c, dtype=float).ravel()
    sol = linprog(-t, A_ub=np.vstack([M,-M]), b_ub=np.ones(2*A.rows),
                  bounds=(None,None), method="highs")
    assert sol.success
    active = np.flatnonzero(sol.ineqlin.marginals < -1e-10)
    both = A.col_join(-A)
    B = both.extract(list(map(int,active)), range(A.cols))
    assert B.is_square
    primal = B.inv()*s.ones(B.rows,1)
    dual = B.T.inv()*c
    assert max(both*primal) <= 1 and min(dual) >= 0
    assert B.T*dual == c and (c.T*primal)[0] == sum(dual)
    return sum(dual)

for degree in range(2,8):
    A = s.Matrix([basis(x,y,degree) for x,y in points])
    c = s.Matrix(basis(*target,degree))
    print("Degree", degree, "columns", A.cols, "rank", A.rank(),
          "rank with target", A.col_join(c.T).rank())
    if degree <= 6:
        bound = certified_extreme(s.diag(*[1/u for u in scales])*A,c)
        print("  Exact optimum verified by primal and dual, numerical value",float(bound))

x,y = s.symbols("x y")
h = x*y*(x-4*y)*(x-y)*(4*x-y)*(580000*x**2-4186500*x*y+7448625*y**2-632880*x+2582064*y-31482)
P = s.expand(x*s.diff(h,x)+y*s.diff(h,y)-h)
D = 3*s.diff(h,x)-4*s.diff(h,y)
evaluate = lambda f, point: f.subs(dict(zip((x,y), point)))
assert all(evaluate(P,p)==0 and evaluate(D,p)!=0 for p in points)
assert evaluate(P,target)!=0 and A.rank()==20 and A.col_join(c.T).rank()==21
assert h.subs(x,0)==h.subs(y,0)==0
print("Exact null polynomial checked on all 28 rows, both binary axes and the target.")
print("Nonzero salt exchange shift at all 28 rows.")
