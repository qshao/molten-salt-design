"""Trace upper boundaries at the positions of archived plotted symbols."""

from pathlib import Path
import hashlib
import tempfile
import subprocess
import sys
import numpy as np
import pandas as pd
from PIL import Image

BASE = Path(__file__).resolve().parent
INPUT = BASE.parents[1] / "mathematical-thermodynamics/overlap36/inputs"
PDF = "f75397616acfa0818275a1a9f5b4a528ddb5410569e18a7f3e24f1537a3119fb"


def trace(pdf):
    assert pdf.is_file() and hashlib.sha256(pdf.read_bytes()).hexdigest() == PDF
    raw = pd.read_csv(INPUT / "iso_pixels.csv").query('event=="upper"')
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdfimages", "-j", str(pdf), tmp + "/fig"], check=True)
        for line in (BASE / "inputs/guides.txt").read_text().splitlines():
            key, *guide = line.split()
            i = {"6": 7, "8": 10, "10": 13}[key[:-1]]
            image = np.array(Image.open(f"{tmp}/fig-{i:03d}.jpg").convert("L"))
            xs, ys = np.transpose([list(map(float, g.split(","))) for g in guide])
            for r in raw[raw.panel == key].itertuples():
                pts = []
                for x in range(int(r.px) - 9, int(r.px) + 11):
                    if abs(x - r.px) > 9:
                        continue
                    y0 = np.interp(x, xs, ys)
                    # Pixel centers at half integers. Ignore isolated markers using a guide
                    # and reject broad overlapping strokes.
                    col = np.where(
                        (np.abs(np.arange(len(image)) - y0) < 10) & (image[:, x] < 125)
                    )[0]
                    for g in np.split(col, np.where(np.diff(col) > 1)[0] + 1):
                        if len(g) and len(g) <= 7:
                            pts.append((x + 0.5, g.mean() + 0.5))
                pred = np.interp(r.px, xs, ys)
                slope = np.max(abs(np.diff(np.interp(r.px + np.arange(-3, 4), xs, ys))))
                rows.append(
                    dict(
                        panel=key,
                        px=r.px,
                        py=r.py,
                        guide=round(pred, 2),
                        slope=round(slope, 2),
                        dots=pts,
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    frame = trace(Path(sys.argv[1]))
    for r in frame.itertuples():
        near = [y for x, y in r.dots if abs(x - r.px) <= 1]
        far = [round(y, 1) for x, y in r.dots if 5 <= abs(x - r.px) <= 6]
        print(r.panel, r.px, r.guide, near, far)
