"""Numerical stress panel and exact cancellation weights for the two nearby feeds.

This computes linear combinations of necessary tests. No candidate liquid
parameter or new state function is fitted.
"""

from itertools import product
from context40 import OUT, save, DATA
from branch import F, prove, composition


def vec(q):
    return "|".join(map(str, q))


def emit(name, n, method, size, res):
    summary, data, checks = res

    def pack(k, y, r):
        bound, rows = r
        for tag, code, u, v, b, w in [
            ("target", "751_" + k, composition(751), y, None, -1)
        ] + [(*z, w) for z, w in rows]:
            yield dict(
                test=name,
                degree=n,
                thermal=method,
                size=size,
                phase=k,
                endpoint=vec(y),
                kind=tag,
                label=code,
                composition=vec(u),
                direction=vec(v),
                weight=str(w),
                constant_Jmol=b if b is not None else "",
                drive_bound_Jmol=bound,
            )

    return [line for k, y, r in checks for line in pack(k, y, r)]


def limits():
    tests = [("free", 0), ("entropy", 0), ("enthalpy", 0)]
    tests += [
        ("gh", b)
        for b in [2000, 4000, 5000, 6000, 8000, 10000, 12000, 16000, 20000, 24000]
    ]
    tests += [("secant", b) for b in (5, 10, 12, 15, 18, 20, 22, 24, 26, 28)]
    out = []
    cert = []
    for n, (method, b) in product(range(3, 8), tests):
        key = f"n{n}_{method}{b}"
        r = prove(n, 0, order=18, thermal=method, size=b)
        s = r[0]
        out.append(dict(test=key, **s))
        if s["excluded"] and n <= 6:
            cert.extend(emit(key, n, method, b, r))
    save(OUT / "branch_limits.csv", out)
    save(OUT / "branch_support.csv", cert)
    print(
        "Main exclusions",
        sum(x["excluded"] for x in out),
        len(out),
        len(cert),
        flush=True,
    )


def shifts():
    out = []

    def project(z, r=F(382, 1000)):
        c = (1 - z) / (1 + r)
        return z, r * c, c

    for n in (4, 5, 6):
        for method, b in [
            ("entropy", 0),
            ("enthalpy", 0),
            ("secant", 15),
            ("gh", 8000),
        ]:
            for i in (-3, -2, -1, 0, 1, 2, 3):
                # horizontal and vertical changes are paired across plotted series,
                # positive moves the point away from the table value in x and down in T
                p = F(2 * i, 921)
                dt = -500 * i / 408
                x = project(composition(751)[0] + p)
                r = prove(
                    n,
                    0,
                    order=18,
                    thermal=method,
                    size=b,
                    t=DATA[751].t - 10 + dt,
                    delta={751: x},
                )[0]
                out.append(
                    dict(
                        scenario="figure_pixels",
                        step=i,
                        feed_A=vec(composition(15)),
                        feed_B=vec(x),
                        **r,
                    )
                )
            for i in (-2, -1, 0, 1, 2):
                # keep A on matching ratio and move its Na fraction in 0.5 mol% steps
                a = project(F(24, 100) + F(i, 200), F(21, 55))
                r = prove(n, 0, order=18, thermal=method, size=b, delta={15: a})[0]
                out.append(
                    dict(
                        scenario="table_Na_half_percent",
                        step=i,
                        feed_A=vec(a),
                        feed_B=vec(composition(751)),
                        **r,
                    )
                )
    save(OUT / "branch_shifts.csv", out)
    print(
        "Composition exclusions", sum(x["excluded"] for x in out), len(out), flush=True
    )


def pairs():
    out = []
    for method, size in [
        ("free", 0),
        ("entropy", 0),
        ("enthalpy", 0),
        ("gh", 8000),
        ("secant", 15),
    ]:
        for t in (749, 750, 751):
            for ids in [(15,), tuple(range(749, t)), (15, *range(749, t))]:
                if not ids or (
                    t == 749
                    and len(ids) == 1
                    and t in [q["target"] for q in out if q["thermal"] == method]
                ):
                    continue
                for n in range(3, 7):
                    r = prove(
                        n, 0, order=18, thermal=method, size=size, ids=ids, target=t
                    )[0]
                    out.append(r)
    save(OUT / "branch_subsets.csv", out)
    print("Subset exclusions", sum(x["excluded"] for x in out), len(out), flush=True)


def tolerances():
    out = []
    for n in range(3, 7):
        for method, size in [
            ("entropy", 0),
            ("enthalpy", 0),
            ("gh", 8000),
            ("secant", 15),
        ]:
            for tol in [10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40]:
                r = prove(n, 0, order=18, thermal=method, size=size, tol=tol)[0]
                out.append(r)
    save(OUT / "branch_tolerance.csv", out)
    print("Tolerance exclusions", sum(x["excluded"] for x in out), len(out), flush=True)


if __name__ == "__main__":
    limits()
    shifts()
    pairs()
    tolerances()
