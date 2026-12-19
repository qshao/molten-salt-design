"""Independent two-ray interval witnesses for cold binary endpoints.

No linear programming or chemical-potential differentiation of the selector.
All calculations use exact decimal or frozen binary64 inputs and mpmath.iv.
"""

from context42 import DATA, OUT, save
from interval41 import I, E, L, RR, lit, fusion_coeffs, g_and_tangent
from math import nextafter


def fusion(c, t):
    a, b, d, e, f = fusion_coeffs()[dict(N="NaF", K="KF", C="CsF")[c]]
    return a + t * (b + d * t + e * L(t)) + f / t


def bound(s, xcs, t, us, m):
    x = [1 - xcs, xcs]
    rt = RR * t

    def g(q):
        return [g_and_tangent(s, q, t, name) for name in ["study38", "SP"]]

    gx = min(q.a for q in g(x))
    ans = {}
    drives = []
    for j, u in enumerate(us):
        z = [(1 - u) * v + u * int(j == k) for k, v in enumerate(x)]
        gz = max(q.b for q in g(z))
        d = sum(a * L(a / b) for a, b in zip(z, x))
        mu = (gz - (1 - u) * gx - m * rt * d) / u
        r = mu + fusion(s[j], t)
        ans["D_" + str(j)] = nextafter(float(r.b), float("inf"))
        drives.append(r)
    if s == "KC":
        # Enlarge the allowed K-in-Cs Henrian solid to the entire interval.
        v = rt * L(E(drives[1] / rt) + E((drives[0] - 10448) / rt))
        drives.append(v)
        ans["D_solution"] = nextafter(float(v.b), float("inf"))
    else:
        ans["D_solution"] = ""
    ans["max_upper"] = nextafter(float(max(d.b for d in drives)), float("inf"))
    return ans


def run():
    rows = []
    for i, us in [(64, (".40", ".1")), (91, (".28", ".046"))]:
        q = DATA[i]
        u = list(map(lit, us))
        for m in ["0", ".1", ".2", ".3", ".4"]:
            for dt in ["0", ".05", ".1", ".5", "1", "2", "3", "4"]:
                y = bound(q.s, lit(q.x[1]), lit(q.t) - 10 - lit(dt), u, lit(m))
                rows.append(
                    dict(id=i, m=m, dt=dt, dx=0, pieces=1, u0=us[0], u1=us[1], **y)
                )
                if dt == "0" and m == ".2":
                    print(i, y)
                    assert y["max_upper"] < 0
        for dx in [".00001", ".00005", ".0001", ".0005", ".001", ".002", ".005", ".01"]:
            # For one counterexample to robustness an endpoint suffices.
            # To certify the whole interval, subdivide outward symmetrically.
            a = lit(q.x[1])
            b = lit(dx)

            def test(x):
                return bound(q.s, x, lit(q.t) - 10, u, lit(".2"))

            j = 0
            todo = [a + I([-1, 1]) * b]
            r = []
            while todo:
                v = todo.pop()
                y = test(v)
                j += 1
                if y["max_upper"] < 0 or j > 512:
                    r.append(y)
                    continue
                if test(v.mid)["max_upper"] >= 0 or v.delta < lit("1e-10"):
                    # Report the whole input box bound if coverage is unresolved.
                    r = [test(a + I([-1, 1]) * b)]
                    break
                todo.extend([I([v.a, v.mid]), I([v.mid, v.b])])
            rows.append(
                dict(
                    id=i,
                    m=".2",
                    dt="0",
                    dx=dx,
                    pieces=len(r),
                    u0=us[0],
                    u1=us[1],
                    **{key: max(y[key] for y in r) for key in r[0]},
                )
            )
    save(OUT / "rays.csv", rows)


if __name__ == "__main__":
    run()
