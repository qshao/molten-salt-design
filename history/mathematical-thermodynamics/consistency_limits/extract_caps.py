"""Recover the end caps of every Fig. 3.3 error bar, even under plot symbols.

Optional verification against the original PDF. This is a decoder for one
identified object with rotations outside this object, not a general PDF parser.
"""

import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
from decimal import Decimal as D

HASH = "ee06d51d984a75805a123912f51fc03f8c3ca7e48239b6518e449c73d826eeb3"
HERE = Path(__file__).resolve().parent
DEST = HERE / "inputs" / "vector_caps.csv"
FIELDS = "T order cap_lower cap_upper horizontal marker_x marker_y".split()


def decode(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected the specified TU Delft repository version")
    stream = (
        subprocess.check_output(["mutool", "show", "-b", str(pdf), "1333"])
        .decode("latin1")
        .splitlines()
    )
    # Line numbers in the uncompressed form XObject. Abscissa is second coordinate.
    # Affine mappings are determined by the two axis lines in the object.
    assert "488.901 157.701 cm" in stream[28]
    assert "0 559.26 l" in stream[51] and "-411.3 0 l" in stream[80]
    assert "77.601 157.701 cm" in stream[571]
    rows = []

    def steps(first, last):
        cmd = " ".join(stream[first - 1 : last])
        return [
            tuple(map(D, r))
            for r in re.findall(
                r"1 0 0 1 ([\d.-]+) ([\d.-]+) cm\s+0 0 m\s+([\d.-]+) ([\d.-]+) l", cmd
            )
        ]

    for t, count, markers, start, end in [
        (1121, 9, 109, 173, 246),
        (1176, 7, 266, 301, 358),
        (1360, 9, 378, 424, 497),
    ]:
        centers = re.findall(
            r"q 1 0 0 1 ([\d.-]+) ([\d.-]+) cm",
            " ".join(stream[markers - 1 : start - 1]),
        )
        assert len(centers) == count
        x = y = D(0)
        ticks = []
        for dx, dy, lx, ly in steps(start, end):
            x += dx
            y += dy
            if ly != 0:
                assert lx == 0 and ly == D("8.28" if t == 1121 else "9.36")
                ticks.append((x, y + ly / 2))
        assert len(ticks) == 2 * count
        for i, (mx, my) in enumerate(centers):
            (u, b), (v, c) = ticks[2 * i : 2 * i + 2]
            assert b == c
            # Center estimates from circle bounding box or triangle centroid.
            # Allow one 0.18 unit plotting step from symbol placement.
            xo, yo = {
                1121: ("0.09", "-4.41"),
                1176: ("3.06", "-5.28"),
                1360: ("6.12", "-.06"),
            }[t]
            xc, yc = D(mx) + D(xo), D(my) + D(yo)
            assert abs(yc - b) <= D(".18") and abs((u + v) / 2 - xc) <= D(".18"), (
                t,
                i,
                u,
                v,
                b,
                xc,
                yc,
            )
            rows.append([t, i + 1, max(u, v), min(u, v), b, xc, yc])
    return rows


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("pdf", type=Path)
    cmd.add_argument(
        "--write", action="store_true", help="replace the compact data file"
    )
    a = cmd.parse_args()
    data = [FIELDS] + [[str(v) for v in r] for r in decode(a.pdf)]
    if a.write:
        with DEST.open("w", newline="") as f:
            csv.writer(f).writerows(data)
    with DEST.open() as f:
        if list(csv.reader(f)) != data:
            raise ArithmeticError("Stored vector coordinates differ")
    print(f"Verified {len(data) - 1} pairs of end caps.")


if __name__ == "__main__":
    main()
