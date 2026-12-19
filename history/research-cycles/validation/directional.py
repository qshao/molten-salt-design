"""Specialize the archived outward-rounded calculation to the LKC face."""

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
    code = code.replace(old, "box[1]=I(0); box[3]=I(0); " + old)
    # Subtract 3.8 (v·dx)^2 from parent curvature, v=(1,0,-1/5,0,0).
    # Enclose constants by rational interval operations.
    mark = "mat H=thermal;"
    assert code.count(mark) == 1
    code = code.replace(
        mark,
        mark
        + """
        I dir[5]={1,0,I(-1)/I(5),0,0};
        for(int i=0;i<N;i++)for(int j=i;j<N;j++)
            H[i][j]=H[i][j]-(I(19)/I(5))*dir[i]*dir[j];""",
    )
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
        for lo in range(650, 950, 10):
            data = encode("published", "F", lo, lo + 10, 0.385)
            r = subprocess.run(
                [str(exe)], input=data, capture_output=True, text=True, check=True
            )
            print(lo, r.stdout.strip(), flush=True)
            results.append(",".join(map(str, [lo, lo + 10, 0.385, *r.stdout.split()])))
            assert r.stdout.startswith("1 ")
    (HERE / "results" / "directional.csv").write_text(
        "low,high,floor,pass,boxes,depth,accepted,skipped\n" + "\n".join(results) + "\n"
    )


if __name__ == "__main__":
    run()
