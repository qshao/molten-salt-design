"""Rebuild separating weights exactly, independent of floating point LP."""

from degrees import HERE, DATA, ps, np, R, Model, CORE
from lab import save, read
from sympy import Matrix, Rational as Q, symbols
from collections import defaultdict
from math import isclose
from fractions import Fraction


def rational(u, n):
    return Q(str(Fraction(u).limit_denominator(n)))


def verify():
    out = HERE / "results"
    groups = defaultdict(list)
    for r in read(out / "refined_witness.csv"):
        groups[r["base"], r["solid"], float(r["T"]), int(r["degree"])].append(r)
    table = []
    details = []
    q = DATA[524]
    assert np.allclose(q.x, [0.21, 0.05, 0.74]) and q.t == 894.15
    z0 = [Q(21, 100), Q(5, 100), Q(74, 100)]
    x = np.array(z0, float)
    u = symbols("u")
    for (base, solid, T, degree), rows in groups.items():
        if degree > 6:
            continue
        m = Model() if base == "study38" else CORE
        forces = ps.states(
            q.s, q.a, m(q.s, q.a, x, T), T, 2500 if solid == "2500" else solid
        )
        powers = [
            (i, j, degree - i - j)
            for i in range(1, degree - 1)
            for j in range(1, degree - i)
        ]
        equations = []
        offsets = []
        for r in rows:
            y = [rational(r["x" + c], 1000) for c in "NKR"]
            assert sum(y) == 1
            pt = np.array(y, float)
            liquid = r["trial"] == "curvature"
            if liquid:
                v = [rational(r["v" + c], 10000000) for c in "NK"]
                v.append(-sum(v))
                w = np.array(v, float)

                # Rebuild total second derivatives by differencing chemical potentials.
                def F(step):
                    return w @ m(q.s, q.a, pt + step * w, T)

                step = 1e-5
                off = (F(-step) - F(step)) / (2 * step)
            else:
                v = [a - b for a, b in zip(y, z0)]
                off = sum(forces[k][0] * f for k, f in zip("NKR", pt))
                if pt[1] > 0:
                    assert pt[0] == 0
                    C = 0 if solid == "2500" else 16 * R * np.log(1.5) * (T - 1098)
                    z = pt[1] * pt[2]
                    off -= R * T * pt[1:] @ np.log(pt[1:]) + z * (2500 + C * z)
            assert abs(off - float(r["offset"])) < 0.005
            start = y if liquid else z0
            variables = [c + u * h for c, h in zip(start, v)]
            # Exact polynomial point and directional derivatives via coefficients.
            col = [int(not liquid)]
            for i, j, k in powers:
                f = (variables[0] ** i * variables[1] ** j * variables[2] ** k).expand()
                col.append(
                    -2 * f.coeff(u, 2) if liquid else f.coeff(u, 0) + f.coeff(u, 1)
                )
            equations.append(col)
            offsets.append(off)
        A = Matrix(equations).T
        b = Matrix([1] + [0] * len(powers))
        weights = A.gauss_jordan_solve(b)[0]
        assert A * weights == b and min(weights) > 0
        bound = sum(float(v) * f for v, f in zip(weights, offsets))
        key = dict(base=base, solid=solid, T=T, degree=degree)
        table.append(
            dict(
                **key,
                bound=bound,
                positive=int(bound > 0),
                terms=len(powers),
                exact_cancellation=True,
                min_weight=float(min(weights)),
                margin_if_offsets_off_by_1_Jmol=bound - float(sum(weights)),
            )
        )
        for r, k in zip(rows, weights):
            details.append(dict(**r, exact_weight=str(k)))
    save(out / "verified.csv", table)
    save(out / "rational_weights.csv", details)
    for n in [4, 5, 6]:
        p = HERE.parent / f"cycle{n}" / "results"
        data = defaultdict(dict)
        for row in read(p / "temperatures.csv"):
            if row["id"].isdigit():
                data[row["model"]][row["id"]] = float(row["error_K"])
        for row in read(p / "scores.csv"):
            if row["panel"] != "full":
                continue
            k = row["model"]
            e = data[k]
            a = abs(np.array(list(e.values())))
            assert len(e) == 391 and isclose(
                np.sqrt(np.mean(a * a)), float(row["rms_K"])
            )
            assert isclose(a.max(), float(row["peak_K"])) and (a < 10).sum() == int(
                row["below10"]
            )
            if k != "SP":
                assert all(
                    abs(v - data["study38"][i]) < 1e-6
                    for i, v in e.items()
                    if len(DATA[int(i)].s) == 2
                )
        assert isclose(max(map(abs, data["study38"].values())), 60.31494764853164)
    for r in read(out / "screen.csv"):
        if r["model"] in data:
            assert (
                abs(max(map(abs, data[r["model"]].values())) - float(r["peak_K"]))
                < 1e-6
            )
    assert len(read(out / "screen.csv")) == 560 and len(table) == 16
    assert sum(int(t["positive"]) for t in table) == 10
    print(
        "All scores checked. Exact coefficient cancellation for 16 refined witnesses."
    )


if __name__ == "__main__":
    verify()
