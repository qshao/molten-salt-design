"""Recover Fig. 12 from the INL PDF without digitizing a raster."""

import csv
import sys
import subprocess
import hashlib
import xml.etree.ElementTree as et
from pathlib import Path
import numpy as np


def recover(pdf):
    assert (
        hashlib.sha256(Path(pdf).read_bytes()).hexdigest()
        == "fe1b707c670e26ece52f20d12347748a55180a1a9cd19f21a94cc979a22f4f2b"
    )
    root = et.fromstring(
        subprocess.check_output(["mutool", "draw", "-F", "trace", "-o", "-", pdf, "15"])
    )
    p = list(root.iter("stroke_path"))
    result = {}
    for panel, start in enumerate([0, 65]):
        frame = p[start]
        assert len(frame) == 6
        a, b, c = [(float(q.get("x")), float(q.get("y"))) for q in list(frame)[:3]]
        bars = [v for v in p[start : start + 65] if len(v) == 11]
        lines = [v for v in p[start : start + 65] if len(v) == 7]
        assert len(lines) * 7 == len(bars)
        for name, line in zip(["Li", "Cs", "Na", "K"], lines):
            for point in line:
                x, y = [float(point.get(s)) for s in "xy"]
                bar = min(
                    bars,
                    key=lambda u: np.hypot(
                        float(u[0].get("x")) - x, float(u[0].get("y")) - y
                    ),
                )
                assert (
                    np.hypot(float(bar[0].get("x")) - x, float(bar[0].get("y")) - y)
                    < 0.2
                )
                temp = 445 + 35 * (x - a[0]) / (b[0] - a[0])
                assert abs(temp - round(temp)) < 0.02
                v = round(temp), name
                scale = (11 if panel else 40) / (c[1] - b[1])
                value = (4 if panel else 0) + (c[1] - y) * scale
                ends = [float(z.get("y")) for z in bar]
                half = (max(ends) - min(ends)) * scale / 2
                if panel:
                    assert abs(value - result[v][0]) < 0.03
                    assert abs(half - result[v][1]) < 0.03
                result[v] = [value, half]
    assert len(result) == 28
    with open("inputs/liquid.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["C", "element", "mass_pct", "half_bar"])
        for k, v in sorted(result.items()):
            w.writerow([*k, *v])
    ref = et.fromstring(
        subprocess.check_output(["mutool", "draw", "-F", "trace", "-o", "-", pdf, "16"])
    )
    series = [q for q in ref.iter("stroke_path") if len(q) == 24]
    assert len(series) == 8

    def read(panel):
        points = np.array(
            [[[float(a.get("x")), float(a.get("y"))] for a in line] for line in panel]
        )
        assert np.ptp(points[:, :, 0], axis=0).max() < 0.2
        return points[0, :, 0], points[[0, 2, 3, 1], :, 1].T

    x, y = read(series[:4])
    dx, dy = read(series[4:])
    t = 370 + (x - 626.761) * 105 / (2894.88 - 626.761)
    val = 55 * (1966.47 - y) / (1966.47 - 326.745)
    np.testing.assert_allclose(t, 445 + (dx - 574.5) / 77, atol=0.07)
    np.testing.assert_allclose(val, 55 * (1802.5 - dy) / 1503, atol=0.05)
    np.savetxt(
        "inputs/factsage.csv",
        np.column_stack([t, val]),
        delimiter=",",
        header="C,Li,Na,K,Cs",
        comments="",
        fmt="%.6f",
    )


if __name__ == "__main__":
    recover(sys.argv[1])
