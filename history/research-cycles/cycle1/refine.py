"""Repeat inconclusive 0.2 tests using narrower temperature bands and more boxes."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from context40 import OUT, save, read
from directed import compile_exe, encode


def run(exe, row, params):
    done = subprocess.run(
        [str(exe)], text=True, input=params, capture_output=True, check=True
    )
    q = done.stdout.split()
    ok, boxes, depth, passed, skipped = map(int, q[:5])
    if ok:
        assert boxes == 2 * (passed + skipped) - 1
    return dict(
        **row,
        success=ok,
        boxes=boxes,
        depth=depth,
        passed=passed,
        skipped=skipped,
        stop=" ".join(q[5:]),
    )


def search(exe):
    values = []
    for q in read(OUT / "stress_curvature.csv"):
        if q["ideal_fraction"] != "0.2" or q["success"] == "1":
            continue
        a, b = int(q["low"]), int(q["high"])
        mid = (a + b) // 2
        for l0, h0 in ((a, mid), (mid, b)):
            row = dict(
                version=q["version"],
                halide=q["halide"],
                low=l0,
                high=h0,
                ideal_fraction=0.2,
            )
            parms = encode(q["version"], q["halide"], l0, h0, 0.2, 40_000_000)
            values.append((row, parms))
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(run, exe, q, p) for q, p in values]
        rows = []
        for future in as_completed(jobs):
            r = future.result()
            print(*r.values(), flush=True)
            rows.append(r)
            save(
                OUT / "refine.csv",
                sorted(rows, key=lambda q: (q["version"], q["halide"], q["low"])),
            )


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        exe = Path(folder) / "run"
        compile_exe(exe)
        search(exe)
