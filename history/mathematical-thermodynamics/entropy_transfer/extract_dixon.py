"""Reconstruct the compact transition ledger from the publisher supplement.
Optional audit only, takes the original DOCX as a command line argument.
"""

import hashlib
import sys
import zipfile
import xml.etree.ElementTree as et
from pathlib import Path
from base28 import IN, save

DIGEST = "65e25ce319f70f8d3acac0e8860d231095751903e800d96bfead11dc262cafef"


def decode(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unrecognized supplement")
    with zipfile.ZipFile(path) as f:
        root = et.fromstring(f.read("word/document.xml"))
    tables = root.findall(".//{*}tbl")

    def table(n):
        for row in tables[n - 1].findall("./{*}tr")[1:]:
            yield [
                "".join(i.text or "" for i in cell.findall(".//{*}t")).strip()
                for cell in row.findall("./{*}tc")
            ]

    for x, t, kind in table(3):
        yield "S3", x, round(1 - float(x), 3), 0, 0, "heat", t, 3, kind
    for n in (4, 5):
        for c, t1, t2, kind in table(n):
            x = float(c.split(",")[0])
            z = (x, 0, 0, round(1 - x, 3)) if n == 4 else (*map(float, c.split(",")), 0)
            for mode, t in zip(("heat", "cool"), (t1, t2), strict=True):
                if t != "N/A":
                    yield f"S{n}", *z, mode, t, 3 if n == 4 else "", kind
    mp = []
    for c, tu, k in table(6):
        x = float(c)
        z = [round((1 - x) * y, 8) for y in (0.465, 0.115, 0.42)]
        t, u = tu.replace(" ", "").split("±")
        kind, mode = k.split(" (On ")
        if kind == "LiCsF2 MP":
            mp.append(float(t))
        yield (
            "S6",
            c,
            *z,
            mode.lower()[:4],
            t,
            u,
            kind.lower() if "MP" not in kind else kind,
        )
    t = [float(row[1]) for row in table(7)]
    assert t[:-1] == mp and abs(t[-1] - sum(mp) / len(mp)) < 1e-8


if __name__ == "__main__":
    save("dixon", "table Cs Li Na K mode T width event", decode(Path(sys.argv[1])), IN)
