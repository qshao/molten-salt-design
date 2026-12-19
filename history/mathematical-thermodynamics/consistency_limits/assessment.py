"""Independent readings of the pre-2020 Capelli et al. phase assessment."""

import hashlib
import subprocess
import sys
from pathlib import Path
import numpy as np
from base27 import INPUTS, save
from independent_cs import CLEAN, X, XMASS, TS, U, SIDE, rms

CHECKSUM = "9825d6d11f20d0725a9c7c8fb2cbe2342a6fcd6c33cb3b40f7f95d53f30f5498"


def recover(pdf):
    assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest() == CHECKSUM
    source = subprocess.check_output(
        ["mutool", "show", "-b", pdf, "pages/7/Contents"]
    ).splitlines()
    out = []
    for s, start, stop in ((0, 604, 790), (1, 800, 932)):
        for i in range(start, stop, 6):
            pos = source[i - 1].split()
            assert pos[7:] == [b"cm", b"0", b"0", b"m"]
            xy = np.array(pos[5:7], float)
            a, b, c = [np.array(row.split()[:2], float) for row in source[i : i + 3]]
            assert np.linalg.norm(c - b + a) < 0.003
            # Vector line segments are polygons with square caps. Project the
            # measurement onto the segment axis and average overlapping strokes.
            out.append([s, *xy, *a, *b, *c])
    return np.array(out)


def predict(s, xLi, segments):
    x = 175.9189 + (1 - xLi) * (454.409 - 175.9189)
    _, u, v, _, _, b, d, c, e = segments[segments[:, 0] == s].T
    m = (d - e) / (b - c)
    y = v + e / 2 + m * (x - u - c / 2)
    ok = (x - u) * (x - u - b) <= 0
    assert ok.any()
    return 600 + 600 * (np.mean(y[ok]) - 516.304) / (709.032 - 516.304)


def main():
    seg = np.loadtxt(INPUTS / "capelli18.csv", delimiter=",", skiprows=1)
    if len(sys.argv) > 1:
        assert np.array_equal(seg, recover(sys.argv[1]))
    rows = []
    scores = []
    for tag, xs in [("nominal", X), ("mass", XMASS)]:
        p = np.array([predict(s, x, seg) for s, x in zip(SIDE, xs)])
        e = p - TS
        for x, t, u, v, a, b in zip(xs, TS, U, p, e, CLEAN):
            rows.append([tag, x, t, u, v, a, a / u, int(b)])
        for part, ok in (("all", np.ones_like(CLEAN)), ("clean", CLEAN)):
            scores.append(
                [
                    tag,
                    part,
                    ok.sum(),
                    rms(e[ok]),
                    max(abs(e[ok])),
                    np.mean(e[ok]),
                    sum(abs(e[ok]) > 2 * U[ok]),
                ]
            )
    save("other_assessment", "basis xLi T u read_K delta scaled resolved", rows)
    save("other_assessment_scores", "basis subset n rms worst bias above2", scores)


if __name__ == "__main__":
    main()
