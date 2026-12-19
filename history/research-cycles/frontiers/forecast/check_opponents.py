"""Certify incompatible predictions by exact integration of two admissible curves."""

from certify_basin import F, D, J, points, drive, OUT, piecewise, csv, json


def verify(y, L, name, keep=None, delta=0):
    shift = y.get("shift", {})
    assert all(abs(q) <= delta for q in shift.values())
    A = piecewise(y, L, -7)

    def value(x, T):
        return max(drive(i, x, T) + J(A(i, x)) for i in [0, 1])

    z = D(".582")
    gaps = [drive(i, z, 600) + J(A(i, z)) for i in [0, 1]]
    gaps.extend([-drive(i, F(i), 1100) for i in [0, 1]])
    for i, (x, t) in points.items():
        if i != name and (keep is None or i in keep):
            x = x + shift.get(i, 0)
            gaps.extend([-value(x, t + 2), value(x, t - 2)])
    x = points[name][0] + shift.get(name, 0)
    t = y["T"]
    e = D(".0001")
    gaps.extend([-value(x, t + e), value(x, t - e)])
    assert all(g > 0 for g in gaps)
    return t, min(float(z.a) for z in gaps)


def run():
    rec = []
    for a in json.loads((OUT / "opponents.json").read_text(), parse_float=F):
        L = a["L"]
        name = a["name"]
        (t, u), (s, v) = [verify(y, L, name) for y in a["sides"]]
        sep = s - t - D(".0002")
        if L >= D("17.51") and name == "B12":
            assert sep > 16
        if L >= D("22.22"):
            assert sep > 20
        rec.append(
            dict(
                target=name,
                L=float(L),
                cold=float(t),
                hot=float(s),
                separation_above=float(sep),
                error_above=float(sep / 2),
                reading_error_above=float(sep / 2 + 2),
                margin=min(u, v),
            )
        )
    assert set((z["target"], z["L"]) for z in rec) == {
        (j, L) for j in ("B11", "B12") for L in (17, 18, 24)
    } | {("B12", 17.51), ("B12", 22.22)}
    with (OUT / "opponents_checked.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rec[0]))
        w.writeheader()
        w.writerows(rec)


if __name__ == "__main__":
    run()
