"""Specialize the archived outward-rounded calculation to the NKC face."""

from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CYCLE = HERE.parent / "cycle1"
sys.path.insert(0, str(CYCLE))
from directed import encode, ORDER  # noqa: E402


def run():
    assert ORDER == "LNKRC"
    code = (CYCLE / "directed.cpp").read_text()
    old = "bool pass=m.prove(box,0);"
    assert code.count(old) == 1
    code = code.replace(old, "box[0]=I(0); box[3]=I(0); " + old)
    results = []
    with TemporaryDirectory() as d:
        src = Path(d) / "face.cpp"
        exe = Path(d) / "face"
        src.write_text(code)
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fno-fast-math",
                str(src),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for lo in range(840, 1050, 10):
            data = encode("published", "F", lo, lo + 10, 0.66)
            r = subprocess.run(
                [str(exe)], input=data, capture_output=True, text=True, check=True
            )
            print(lo, r.stdout.strip(), flush=True)
            results.append(",".join(map(str, [lo, lo + 10, 0.66, *r.stdout.split()])))
            assert r.stdout.startswith("1 ")
    (HERE / "results" / "face.csv").write_text(
        "low,high,floor,pass,boxes,depth,accepted,skipped\n" + "\n".join(results) + "\n"
    )


if __name__ == "__main__":
    run()
