"""Exact symbolic checks for flinak.tex. Run with Python 3 and SymPy."""
import sympy as sp

x, y, T, R, a, b, c, r, t = sp.symbols("x y T R a b c r t")
z = 1 - x - y
# Nominal fractions used as exact numbers for the algebra only.
e = sp.Matrix([93, 23, 84]) / 200
at_e = {x: e[0], y: e[1]}
p = x * y * z
u = sp.Matrix([x, y])
d = u - e[:2, :]
A = sp.Matrix([[a, b], [b, c]])
dg = R * T * p * d.dot(A * d)
assert all(dg.subs(edge) == 0 for edge in [{x: 0}, {y: 0}, {y: 1 - x}])
assert dg - T * dg.diff(T) == 0
assert -T * dg.diff(T, 2) == 0
for n in (3, 4, 5):
    basis = sp.Matrix([p * x**i * y**(j-i) for j in range(n-2) for i in range(j+1)])
    data = basis.row_join(basis.jacobian(u)).T.subs(at_e)
    dim = len(basis) - data.rank()
    assert dim == {3: 0, 4: 0, 5: 3}[n]
    print(f"degree <= {n}: {dim} free directions")

def gradient(f):
    return sp.Matrix([f.diff(q) for q in u])

# Liquid tangent plane evaluated at an arbitrary solid composition.
solid = sp.Matrix([r, t])
plane = dg + (solid - u).dot(gradient(dg))
assert plane.subs(at_e) == 0
response = gradient(plane).subs(at_e)
scale = 2 * R * T * p.subs(at_e)
assert (response - scale * A * (solid - e[:2, :])).applyfunc(sp.expand).is_zero_matrix
# Example with TWO independent solid offsets, expressed in their own basis.
v1, v2 = sp.eye(2).columnspace()
def sensitivities(pairs):
    slopes = sp.Matrix([w.dot(A * v) for w, v in pairs])
    return slopes.jacobian([a, b, c]).rank()
assert sensitivities([(v1, v1), (v1, v2), (v1, v1 + v2)]) == 2
assert sensitivities([(v1, v1), (v1, v2), (v2, v2)]) == 3
print("Edge, caloric, tangent, slope and measurement-rank checks passed.")
