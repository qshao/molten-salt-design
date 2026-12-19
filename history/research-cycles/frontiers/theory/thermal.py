"""Enclose the Hessian of g_parent(T)-g_parent(T0) on a whole ternary face."""

from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import pandas as pd
from enclose import source, patch, OUT
from directed import encode, interval, iv


def thermal_source():
    code = source()
    # beta here is the signed beta difference. Use a box enclosure for either sign.
    code = patch(
        code, "if(upper){\n                I q=0;", "{\n                I q=0;"
    )
    code = patch(
        code,
        "u=-eta*beta*k[i]*(d[i]-r)*k[j]*(d[j]-r)/q;",
        """u=eta*beta*k[i]*(d[i]-r)*k[j]*(d[j]-r)/q;
                if(upper)u=-u;""",
    )
    return code


def build(temp):
    exe = Path(temp) / "thermal"
    cpp = Path(temp) / "thermal.cpp"
    cpp.write_text(thermal_source())
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-fast-math",
            str(cpp),
            "-o",
            str(exe),
        ],
        check=True,
    )
    return str(exe)


def subtract(a, b):
    def vals(row):
        return iv.mpf([float(f) for f in row.split()])

    return " ".join(map(str, interval(vals(a) - vals(b))))


def ranges(low, high, ref, bound, limit):
    # hessian() builds 1-rel times the ideal metric for lower and rel-1 for upper.
    lines = encode("published", "F", low, high, bound, limit=limit).splitlines()
    other = encode(
        "published", "F", ref - 1e-8, ref + 1e-8, bound, limit=limit
    ).splitlines()
    assert len(lines) == len(other)
    assert lines[4:14] == other[4:14]
    assert lines[39:] == other[39:]
    for i in [2, *range(14, 39)]:
        lines[i] = subtract(lines[i], other[i])
    # All temperature-independent overlap and symbolic contributions cancel.
    lines[64:189] = ["0 0"] * 125
    lines[189:] = ["0"]
    return lines


def trial(exe, s, low, high, ref, bound, limit=300000):
    upper = bound > 0
    args = [int(s == "LKC"), int(upper)] + [0] * 12
    lines = ranges(low, high, ref, 1 + bound, limit)
    lines.insert(1, " ".join(map(str, args)))
    r = subprocess.run(
        [exe], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True
    )
    vals = r.stdout.split()
    return dict(
        system=s,
        low=low,
        high=high,
        ref=ref,
        bound=bound,
        success=int(vals[0]),
        boxes=int(vals[1]),
        depth=int(vals[2]),
        extra=" ".join(vals[5:]),
    )


def run():
    rows = []
    with TemporaryDirectory() as tmp:
        exe = build(tmp)
        for s, t0, t1, ref, bounds in [
            ("NKC", 830, 1050, 937.671568627451, (-0.06, 0.09)),
            ("LKC", 650, 950, 850.0, (-0.32, 1.3)),
            ("LKC", 650, 950, 950.0, (-0.25, 1.55)),
        ]:
            for bound in bounds:
                for t in range(t0, t1, 10):
                    r = trial(exe, s, t, t + 10, ref, bound)
                    rows.append(r)
                    print(
                        s,
                        t,
                        ref,
                        bound,
                        r["success"],
                        r["boxes"],
                        r["extra"],
                        flush=True,
                    )
    pd.DataFrame(rows).to_csv(OUT / "thermal_test.csv", index=False)


if __name__ == "__main__":
    run()
