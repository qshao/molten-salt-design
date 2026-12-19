"""Apply the existing outward interval proof on the Li-K-Rb feed segment."""

from pathlib import Path
import subprocess
import tempfile
from context41 import save, OUT, DATA
from directed import encode
import numpy as np


def compile_local(folder):
    source = Path(__file__).resolve().parents[1] / "cycle1" / "directed.cpp"
    code = source.read_text()
    needle = "bool pass=m.prove(box,0);"
    assert code.count(needle) == 1
    code = code.replace(needle, "for (auto& v:box) read(v);\n    " + needle)
    p = Path(folder) / "local.cpp"
    p.write_text(code)
    dest = Path(folder) / "local"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-fast-math",
            str(p),
            "-o",
            str(dest),
        ],
        check=True,
    )
    return dest


def boxtext(d):
    x, y = [np.array(DATA[i].x) for i in (517, 523)]
    rows = np.array([[min(a, b) - d, max(a, b) + d] for a, b in zip(x, y)])
    # Additional decimal padding covers decimal to float conversion and the subtraction.
    rows[:, 0] -= 1.0e-8
    rows[:, 1] += 1.0e-8
    box = np.zeros((5, 2))
    box[[0, 2, 3]] = rows
    return " ".join(map(str, box.ravel())) + "\n"


def check(exe, d, ratio):
    # Include the wider 523 sensitivity window and both temperature endpoints.
    buf = encode("published", "F", 693, 734, ratio, 400000) + boxtext(d)
    p = subprocess.run([exe], input=buf, text=True, capture_output=True, check=True)
    ok, calls, depth, passed, skip, *stop = p.stdout.split()
    if int(ok):
        assert int(calls) == 2 * (int(passed) + int(skip)) - 1
    return dict(
        redistribution=d,
        ratio=ratio,
        lower_K=693,
        upper_K=734,
        passed=int(ok),
        calls=int(calls),
        depth=int(depth),
        certified=int(passed),
        outside=int(skip),
        unresolved=" ".join(stop),
    )


if __name__ == "__main__":
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = compile_local(tmp)
        for d in [0.0, 0.005, 0.01, 0.02, 0.03, 0.04]:
            for r in [0.5, 0.8, 0.9, 0.95, 0.99]:
                result = check(exe, d, r)
                print(d, r, result["passed"], result["calls"], flush=True)
                results.append(result)
    save(OUT / "local_curvature.csv", results)
