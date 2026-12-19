"""An anisotropic bound in the direction exchanging LiF and the K/Rb group."""

from pathlib import Path
import tempfile
import subprocess
from context41 import save, OUT, R, HERE41
from directed import encode, interval, rounded
from local_curvature import boxtext
from surfaces import empirical


def build(tmp):
    code = (HERE41.parent / "cycle1" / "directed.cpp").read_text()
    kernel = (HERE41 / "local_metric.cpp").read_text()
    source = (
        code[: code.index("bool Model::test(")]
        + kernel
        + code[code.index("bool Model::prove(") :]
    )
    needle = "bool pass=m.prove(box,0);"
    assert source.count(needle) == 1
    source = source.replace(
        needle,
        "for(auto& v:box) read(v);\n    read(coeffL);cin>>use_SP;\n"
        "    for(auto &c:coefficient) for(auto &v:c) read(v);\n    " + needle,
    )
    path = Path(tmp) / "metric.cpp"
    path.write_text(source)
    exe = Path(tmp) / "proof"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-fast-math",
            str(path),
            "-o",
            str(exe),
        ],
        check=True,
    )
    return exe


def coefficients(Tmin, Tmax):
    pairs = []
    for p in ["LK", "LR", "KR"]:
        h, s = empirical(p, "F")
        for hh, ss in zip(h, s):

            def f(t):
                return (rounded(hh) / t - rounded(ss)) / rounded(R)

            lo, hi = (Tmin, Tmax) if hh < 0 else (Tmax, Tmin)
            pairs += interval(f(lo), f(hi))
    return pairs


def check(exe, name, d, a, b):
    temp = (693, 735)
    buf = encode("published", "F", *temp, a, 150000) + boxtext(d)
    buf += (
        " ".join(map(str, [*interval(b), int(name == "SP"), *coefficients(*temp)]))
        + "\n"
    )
    p = subprocess.run([exe], input=buf, text=True, capture_output=True, check=True)
    ok, calls, depth, passed, skip, *stop = p.stdout.split()
    if int(ok):
        assert int(calls) == 2 * (int(passed) + int(skip)) - 1
    return dict(
        model=name,
        d=d,
        a=a,
        b=b,
        passed=int(ok),
        calls=int(calls),
        depth=int(depth),
        certified=int(passed),
        outside=int(skip),
        stop=" ".join(stop),
    )


def run():
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        rows = []
        for name, ab in [
            ("study38", [(0.95, 5), (0.99, 5.5), (0.99, 5.8)]),
            ("SP", [(0.70, 4.5), (0.75, 5), (0.8, 5)]),
        ]:
            for d in [0.01, 0.02, 0.025, 0.03, 0.035, 0.04]:
                for a, b in ab:
                    r = check(exe, name, d, a, b)
                    print(name, d, a, b, r["passed"], r["calls"], flush=True)
                    rows.append(r)
        save(OUT / "anisotropy.csv", rows)


if __name__ == "__main__":
    run()
