"""Independent arithmetic checks and graphical sensitivity. Requires NumPy and SciPy."""

import numpy as np
from scipy.interpolate import PchipInterpolator
import csv
from pathlib import Path

here = Path(__file__).resolve().parent


def load(name):
    with (here / name).open() as f:
        return list(csv.DictReader(f))


points = load("temperatures.csv")
knots = load("knots.csv")
original = load("order_decisions.csv")
frozen = {r["id"]: r for r in original}
results = []
for score in load("comparison.csv"):
    group = [
        r for r in points if all(r[k] == score[k] for k in ["model", "system", "panel"])
    ]
    assert len(group) == int(score["N"])
    flag = {
        "ordered": "ordered",
        "full A": "included_in_article",
        "full B": "included_with_SP_diagram",
    }[score["panel"]]
    assert {r["id"] for r in group} == {
        r["id"]
        for r in original
        if r["system"] == score["system"] and r[flag] == "True"
    }
    x, y, t = np.array(
        [[float(r[k]) for k in ["x", "T_K", "calculated_K"]] for r in group]
    ).T
    e = np.abs(t - y)
    assert abs(np.sqrt(e @ e / len(e)) - float(score["RMSE_K"])) < 1e-9
    assert abs(e.max() - float(score["worst_K"])) < 1e-9
    assert group[e.argmax()]["id"] == score["worst_id"] and (e < 10).sum() == int(
        score["below10"]
    )
    if score["model"] == "Basin 2008":
        exp = (
            np.where(
                x > 0.582,
                np.polyval([-0.063255, -3.4198, 607.2], 100 * (1 - x)),
                np.polyval([-0.00071877, -0.023368, -3.4562, 773.97], 100 * x),
            )
            + 273.15
        )
        np.testing.assert_allclose(t, exp, atol=1e-10, rtol=0)
    path = [
        r
        for r in knots
        if r["model"] == score["model"] and r["system"] == score["system"]
    ]
    if not path:
        continue
    u, v = np.array([[float(r["x"]), float(r["T_K"])] for r in path]).T
    q = v.argmin()
    assert (np.diff(v[: q + 1]) < 0).all() and (np.diff(v[q:]) > 0).all()
    np.testing.assert_allclose(t, np.interp(x, u, v), atol=1.0e-10, rtol=0)
    # Test interpolation and a two-pixel shift of the model ordinate only.
    # The shift concerns the calculated diagram only. Observations stay fixed.
    delta = 2 * (
        2
        if "Tkachev" in score["model"]
        else (800 if score["system"] == "NC-F" else 600) / 924
        if "Elterman" in score["model"]
        else 500 / 1302
    )
    err = abs(PchipInterpolator(u, v)(x) - y)
    results.append(
        {
            **score,
            "pchip_RMSE": np.sqrt(np.mean(err**2)),
            "pchip_worst": err.max(),
            "two_px_K": delta,
            "minus2px_lower_RMSE": np.sqrt(np.mean(np.maximum(e - delta, 0) ** 2)),
            "plus2px_upper_RMSE": np.sqrt(np.mean((e + delta) ** 2)),
        }
    )
with (here / "sensitivity.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys())
    writer.writeheader()
    writer.writerows(results)
print(
    "Verified",
    len(points),
    "temperatures and",
    len(load("comparison.csv")),
    "comparisons",
)
