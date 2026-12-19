"""Optional check of relative peak positions, INL Fig. 6. No absolute ordinates."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import subprocess
from xml.etree.ElementTree import parse
from hashlib import sha256
import numpy as np
from base28 import IN, save


def extract(pdf):
    assert (
        sha256(pdf.read_bytes()).hexdigest()
        == "fe1b707c670e26ece52f20d12347748a55180a1a9cd19f21a94cc979a22f4f2b"
    )
    with TemporaryDirectory() as tmp:
        xml = Path(tmp) / "trace.xml"
        subprocess.run(
            ["mutool", "draw", "-F", "trace", "-o", str(xml), str(pdf), "11"],
            check=True,
        )
        paths = list(parse(xml).iter("stroke_path"))

    def x(p):
        scale, _, _, _, offset, _ = map(float, p.attrib["transform"].split())
        return np.array([scale * float(q.attrib["x"]) + offset for q in p])

    lo, hi = x(paths[0])[0], x(paths[7])[0]

    def deg(p):
        return 350.0 + 175.0 * (x(p) - lo) / (hi - lo)

    check = np.array([deg(p)[0] for p in paths[12:16]])
    np.testing.assert_allclose(check, [372.3, 470.5, 378.6, 452.9], atol=0.005)
    rows = []
    for rate, p, size in zip(
        (1, 4, 7, 10), paths[8:12], (63, 84, 94, 100), strict=True
    ):
        assert len(p) == size
        t = deg(p)
        y = np.array([float(q.attrib["y"]) for q in p])
        assert np.all(np.diff(t) > 0)
        for left, right in ((370, 410), (420, 483)):
            j = np.argmin(np.where((t > left) & (t < right), y, np.inf))
            assert y[j - 1] > y[j] < y[j + 1]
            rows.append([rate, left, right, j, t[j - 1], t[j], t[j + 1]])
    save("inl_peaks", "rate low high index left center right", rows, IN)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
