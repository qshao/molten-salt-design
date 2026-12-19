"""Two-sided enclosure of parent curvature after a rank-one subtraction.

Use the inherited outward-rounded interval implementation on each fluoride triangle.
For an upper bound replace H by minus the nonideal H, change the ideal diagonal,
and add the positive coherent outer product using interval arithmetic.
"""

from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys
import pandas as pd

HERE = Path(__file__).resolve().parent
CYCLE = HERE.parents[1] / "cycle1"
sys.path.insert(0, str(CYCLE))
from directed import encode, ORDER  # noqa:E402

OUT = HERE.parent / "results"


def patch(code, a, b):
    assert code.count(a) == 1
    return code.replace(a, b)


def source():
    code = (CYCLE / "directed.cpp").read_text()
    code = patch(
        code,
        "struct Model {",
        """struct Model {
    bool upper=false;
    I lambda;
    vec direction;""",
    )
    code = patch(
        code,
        "mat H=thermal;",
        """mat H=thermal;
        for(int i=0;i<N;i++)for(int j=i;j<N;j++)
            H[i][j]=H[i][j]-lambda*direction[i]*direction[j];""",
    )
    code = patch(code, "(1-rel)/max(1.e-13,X[i].h)+term2", "term2")
    code = patch(
        code,
        "    return H;",
        """    for(int i=0;i<N;i++){
        if(upper)for(int j=i;j<N;j++)H[i][j]=-H[i][j];
        H[i][i]=H[i][i]+(upper?rel-1:1-rel)/max(1.e-13,X[i].h);
    }
    return H;""",
    )
    # Keep the sharper inherited lower proof. For upper use the exact range
    # of the positive radial term, not its underestimate at just the endpoints.
    code = patch(
        code,
        "I u=b*v[i]*v[j];",
        """I u=b*v[i]*v[j];
            if(upper){
                I q=0;
                for(int k0=0;k0<N;k0++)q=q+k[k0]*X[k0];
                q=I(qmin,min(q.h,k[0].h));
                u=-eta*beta*k[i]*(d[i]-r)*k[j]*(d[j]-r)/q;
            }""",
    )
    code = patch(
        code,
        "cin>>m.cap;",
        """cin>>m.cap;
    int omit;
    cin>>omit>>m.upper;
    read(m.lambda);
    for(auto& entry:m.direction)read(entry);""",
    )
    code = patch(
        code,
        "bool pass=m.prove(box,0);",
        "box[omit]=I(0); box[3]=I(0); bool pass=m.prove(box,0);",
    )
    return code


def compile_in(temp):
    exe = Path(temp) / "enclose"
    cpp = Path(temp) / "enclose.cpp"
    cpp.write_text(source())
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


def test(exe, s, low, high, ratio, upper, lam=None, a=None, cap=1000000):
    from directed import interval

    assert ORDER == "LNKRC"
    if lam is None:
        lam = 3.8 if s == "LKC" else 0.0
    if a is None:
        a = [1, 0, -0.2, 0, 0]
    omit = 1 if s == "LKC" else 0
    args = [omit, int(upper), *interval(lam)]
    for z in a:
        args.extend(interval(z) if z else [0.0, 0.0])
    enc = encode("published", "F", low, high, ratio, limit=cap)
    first, other = enc.split(None, 1)
    data = first + " " + " ".join(map(str, args)) + " " + other
    r = subprocess.run([exe], input=data, capture_output=True, text=True, check=True)
    vals = r.stdout.split()
    return dict(
        system=s,
        low=low,
        high=high,
        ratio=ratio,
        upper=upper,
        lam=lam,
        success=int(vals[0]),
        boxes=int(vals[1]),
        depth=int(vals[2]),
        accepted=int(vals[3]),
        skipped=int(vals[4]),
        extra=" ".join(vals[5:]),
    )


def run():
    rows = []
    with TemporaryDirectory() as tmp:
        exe = compile_in(tmp)
        for s, t0, t1, bounds in [
            ("NKC", 840, 1050, (0.70, 1.15)),
            ("LKC", 650, 950, (0.385, 2.3)),
        ]:
            for upper, bound in enumerate(bounds):
                for t in range(t0, t1, 10):
                    r = test(exe, s, t, t + 10, bound, upper)
                    rows.append(r)
                    print(
                        s,
                        upper,
                        bound,
                        t,
                        r["success"],
                        r["boxes"],
                        r["extra"],
                        flush=True,
                    )
    pd.DataFrame(rows).to_csv(OUT / "relative_enclosure.csv", index=False)


if __name__ == "__main__":
    run()
