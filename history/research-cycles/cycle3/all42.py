"""Phase-complete stress test for LiF-NaF-CsF under explicit physical bounds."""

from fractions import Fraction as F
from mpmath import iv
from context42 import R, OUT, save, DATA, read, INPUT
from boxes42 import exact as I, feeds, directed, up, down

iv.dps = 42


def dry(T):
    f = {}
    for q in read(INPUT / "fusion.csv"):
        if q["salt"] not in ("LiF", "CsF"):
            continue
        a, b, c, e, h = [I(q[k]) for k in "abcef"]
        f[q["salt"][0]] = a + T * (b + c * T + e * iv.ln(T)) + h / T
    f["LC"] = 22300 - I("18.011") * T
    return f


def other(T, bb, m):
    """Pure L and C and the equiatomic compound at the same high test."""
    f = dry(T)
    rt = I(R) * T
    xl, _, xc = [I(max(c)) for c in zip(*bb)]
    p = I(".55")
    q = I(".25")
    z = (I(".5") - q) / (p - q)

    def kl(v):
        return v * iv.ln(v / xl) + (1 - v) * iv.ln((1 - v) / xc)

    # Hot liquid on the two edges <= this all-solid alternative. It suffices
    # to apply the mixing inequality with both binary limiting compositions.
    gl = -(2 * p - 1) * f["L"] - 2 * (1 - p) * f["LC"]
    gc = -(1 - 2 * q) * f["C"] - 2 * q * f["LC"]
    sep = {"L": -iv.ln(xl), "C": -iv.ln(xc), "LC": z * kl(p) + (1 - z) * kl(q)}
    gaps = {"L": f["L"], "C": f["C"], "LC": f["LC"] + z * gl + (1 - z) * gc}
    return {
        k: (up(gaps[k] - I(m) * rt * sep[k]), up(gaps[k] / (rt * sep[k]))) for k in gaps
    }


def stress(
    case, dx, frame, ratio, mg, w, rounding, delta, goal, h=15000, m=F(1, 5), M=2
):
    aa, bb = feeds(dx, frame, ratio, mg, w, rounding)
    bound = directed(aa, bb)
    # Exact frame extremes account for common offsets in calibration.
    a = F(1350) - F(700) * (F(196) - dx - frame) / 376 + goal
    b = F("1037.3") - delta - goal
    if b <= a:
        return None
    U = I(b)
    L = I(a)
    v = other(U, bb, m)
    # The coarse upper-curvature inequality drops the favorable lower term.
    # Valid through every solid endpoint, no minimizer differentiability needed.
    key = ("L", "N", "C", "LC", "LN")
    residual = {
        k: up(U * (I(R) * I(M) * bound[i] / 2 - I(h) * (1 / L - 1 / U)))
        for i, k in enumerate(key)
        if k in ["N", "LN"]
    }
    result = dict(
        case=case,
        dx=dx,
        frame=frame,
        ratio=ratio,
        mg=mg,
        min_mass=w,
        rounding=rounding,
        temp_loss=delta,
        goal=float(goal),
        h=h,
        m=float(m),
        M=M,
        T_a=float(a),
        T_b=float(b),
        **{k: r[0] for k, r in v.items()},
        **residual,
        min_m=max(z[1] for z in v.values()),
        min_M=min(down(2 * I(h) * (1 / L - 1 / U) / (I(R) * bound[j])) for j in [1, 4]),
    )
    result["gap"] = min(-result[k] for k in key)
    result["excluded"] = int(result["gap"] > 0)
    return result


def run():
    assert DATA[106].x[0] == 0.55 and DATA[120].x[0] == 0.25
    assert max(DATA[i].t + DATA[i].width for i in (106, 120)) < 850
    rows = []
    stronger = []
    for scenario, ratio, mg, w, rounding, delta, frame in [
        ("label", "same", "0", 100, "0", 0, 0),
        ("reverse", "inverse", "0", 100, "0", 3, 0),
        ("frame_mass", "inverse", "0.1", 100, "0", 3, 1),
        ("large_batch", "inverse", "0.1", 150, "0", 3, 1),
        ("round_ratio", "round", "0.1", 100, "0", 3, 1),
        ("wide", "wide", "0.1", 100, "0", 3, 1),
        ("round_feed", "inverse", "0", 100, "0.005", 3, 1),
        ("double_mass", "inverse", "0.2", 100, "0", 3, 1),
    ]:
        for dx in range(7):
            if dx <= 4:
                for target in range(10, 26):
                    q = stress(
                        scenario,
                        dx,
                        frame,
                        ratio,
                        mg,
                        w,
                        rounding,
                        delta,
                        F(target),
                        h=22000,
                    )
                    if q:
                        stronger.append(q)
            for goal in [F(10), F(11), F(12), F(14), F(15), F(18), F(19)]:
                q = stress(scenario, dx, frame, ratio, mg, w, rounding, delta, goal)
                if q:
                    assert q["T_b"] > 990
                    rows.append(q)
                    if q["dx"] == 3 and q["goal"] == 10:
                        print(
                            scenario,
                            *(
                                round(q[k], 2)
                                for k in [
                                    "gap",
                                    "min_m",
                                    "min_M",
                                    "L",
                                    "C",
                                    "LC",
                                    "N",
                                    "LN",
                                ]
                            ),
                        )
    save(OUT / "combined.csv", rows)
    save(OUT / "strong.csv", stronger)


if __name__ == "__main__":
    run()
