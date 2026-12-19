"""Interval check of a simultaneous single-Gibbs-liquid decision."""

from check_design import points, D, OUT, F, export, json, csv
from certify_basin import piecewise, drive, J
from statistics import mean


def run():
    z = json.loads((OUT / "decision_curve.json").read_text(), parse_float=F)
    A = piecewise(z, 24, -6)
    with (OUT / "design_predict24.csv").open() as f:
        target = {r["target"]: r for r in csv.DictReader(f)}
    assert set(points) - set(target) == set("B3 B4 B7 B10 B11 B12 B13".split())

    def g(x, t):
        return max(drive(s, x, t) + J(A(s, x)) for s in (0, 1))

    assert all(
        drive(s, D(".582"), 600) + J(A(s, D(".582"))) > 0 and drive(s, F(s), 1100) < 0
        for s in [0, 1]
    )
    out = []
    for i, (x, t) in points.items():
        p = z["forecast"][i]
        e = D(".00001")
        assert g(x, p + e) < 0 and g(x, p - e) > 0
        radius = None
        if i not in target:
            assert g(x, t + 2) < 0 and g(x, t - 2) > 0
        else:
            r = target[i]
            radius = (
                D(r["max_measurement_error"])
                + abs(p - D(r["forecast"]))
                + e
                + D(".0000001")
            )
            assert radius < 10 and abs(p - D(r["forecast"])) + e < D(".0501")
        out.append(
            dict(
                id=i,
                x=float(x),
                use="input" if radius is None else "predicted",
                obs=float(t),
                T=float(p),
                error=float(p - t),
                radius=float(radius) if radius else None,
            )
        )
    export(out, "decision_checked.csv")
    a = [r for r in out if r["radius"]]
    print(
        mean(r["error"] ** 2 for r in a) ** 0.5,
        max(abs(r["error"]) for r in a),
        max(r["radius"] for r in a),
    )


if __name__ == "__main__":
    run()
