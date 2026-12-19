"""Out-of-rank checks for ternary sections and quaternary mixtures.

The historical binary comparator for mixtures is a new extrapolation here.
No explicit ternary interactions are added. Chemical potentials are always
derived from a single Gibbs function.
"""

from itertools import combinations, product
import numpy as np
from ladder35 import R, read, save, CODE, CATS
from solids36 import point, liquid, metrics, SP
from shape36 import MODELS
from experiment36 import SAMPLES


def extend(s, a, x, t, scheme):
    """Kohler and symmetric Muggianu interpolation."""
    e = 0.0
    grad = np.zeros_like(x)
    for i, j in combinations(range(len(s)), 2):
        row = SP[s[i] + s[j], a]
        if row["x"] != s[i]:
            i, j = j, i
        h0, h1, h2, h12, s0, s1 = (
            float(row[k]) for k in ("h0", "h1", "h2", "h12", "s0", "s1")
        )
        v = x[i] + x[j]
        if scheme == "Kohler":
            u = x[i] / v
            ui, uj = (1 - u) / v, -u / v
        elif scheme == "Muggianu":
            u = 0.5 * (1 + x[i] - x[j])
            ui, uj = 0.5, -0.5
        else:
            raise ValueError(scheme)
        g = h0 + h1 * u + h2 * u * u + h12 * u * (1 - u) - t * (s0 + s1 * u)
        slope = h1 + 2 * h2 * u + h12 * (1 - 2 * u) - t * s1
        e += x[i] * x[j] * g
        grad[i] += x[j] * (g + x[i] * ui * slope)
        grad[j] += x[i] * (g + x[j] * uj * slope)
    return R * t * np.log(x) + grad + e - grad @ x, e


def kohler(s, a, x, t):
    return extend(s, a, x, t, "Kohler")[0]


def muggianu(s, a, x, t):
    return extend(s, a, x, t, "Muggianu")[0]


POOL = {k: v for k, v in MODELS.items() if k != "SP"}
POOL.update({"Kohler": kohler, "Muggianu": muggianu})
CUTS = ("printed", "reversed", "S5", "swapped")
AXES = {r["panel"]: r for r in read("iso_axes", "inputs")}


def section(p, z, scenario="printed"):
    a = AXES[p]
    cut, ratio = a["cut"], float(a["ratio"])
    if p.startswith("6"):
        if scenario == "S5":
            cut = "CL"
            ratio = 0.404 / 0.456 if p == "6a" else 0.39 / 0.21
        elif scenario == "reversed":
            ratio = 1.0 / ratio
        elif scenario == "swapped":
            cut = "CL"
            ratio = 1.85 if p == "6a" else 0.887
    if cut == "N":
        return np.stack((np.full_like(z, ratio), 1 - ratio - z, z), axis=-1)
    return np.stack(
        [
            (1 - z) * ratio / (1 + ratio)
            if u == cut[0]
            else (1 - z) / (1 + ratio)
            if u == cut[1]
            else z
            for u in a["sys"]
        ],
        axis=-1,
    )


def value(z, low, h, w):
    v = float(z)
    a = np.array(
        [
            (v + i - low - j) / (h + k - low - j)
            for i, j, k in product((-w, w), repeat=3)
        ]
    )
    return np.r_[(v - low) / (h - low), a.min(), a.max()]


def pixels():
    for row in read("iso_pixels", "inputs"):
        p = row["panel"]
        a = AXES[p]
        x0, x1, span, y0, y1, hi, lo = [
            float(a[k]) for k in "x0 x1 span y0 y1 high low".split()
        ]
        zz = span * value(row["px"], x0, x1, 2.0)
        y, low, h = lo + (hi - lo) * value(row["py"], y1, y0, 2.0)
        for case in CUTS if p.startswith("6") else ["printed"]:
            x = section(p, zz, case)
            yield [p, a["sys"], case, row["event"], *zz, y, low, h, *x[0], *x[1], *x[2]]


def section_scores():
    data = []
    scores = []
    for name, law in POOL.items():
        rows = []
        for p, s, case, event, u, ulo, uhi, t, lo, hi, *v in pixels():
            if event != "upper":
                continue
            x = np.reshape(v, (3, 3))
            assert np.min(x) > 0 and np.allclose(x.sum(axis=1), 1)
            samples = [point(s, "F", xi, law) for xi in x]
            tcalc, sol, y = samples[0]
            gap = min(max(0, vv - hi, lo - vv) for vv, _, _ in samples)
            row = [
                name,
                s,
                p,
                case,
                u,
                ulo,
                uhi,
                *x[0],
                t,
                lo,
                hi,
                sol,
                y,
                tcalc,
                samples[1][0],
                samples[2][0],
                tcalc - t,
                gap,
            ]
            data.append(row)
            rows.append(row)
        for c in CUTS:
            active = [q for q in rows if q[3] == c or q[1] != "LNC"]
            assert len(active) == 70
            for group in ["overall", "LNC", "LKC", "NKC", *AXES]:
                sect = [q for q in active if group == "overall" or group in q[1:3]]
                if c != "printed" and group not in ("overall", "LNC", "6a", "6b"):
                    continue
                err = np.array([q[-2] for q in sect])
                gap = np.array([q[-1] for q in sect])
                bad = sect[np.argmax(abs(err))]
                scores.append(
                    [
                        name,
                        c,
                        group,
                        len(sect),
                        *metrics(err),
                        *metrics(gap),
                        sum(gap <= 0),
                        bad[2],
                        bad[4],
                        bad[10],
                        bad[15],
                        bad[13],
                    ]
                )
    save(
        "sections",
        "law system panel case u ulo uhi x1 x2 x3 T Tmin Tmax solid y calculated low_x high_x error gap",
        data,
    )
    save(
        "section_scores",
        "law case group n rms peak gap_rms gap_peak plausible worst_panel u T calculated solid",
        scores,
    )


HOST = np.array([0.465, 0.115, 0.420])
MASS = np.array([25.939, 41.988, 58.097, 151.904])
U10 = (0.1 / MASS[-1]) / (0.9 / (HOST @ MASS[:3]) + 0.1 / MASS[-1])


def host(u):
    return np.r_[(1 - u) * HOST, u]


def observations():
    for q in SAMPLES[12:20]:
        yield "primary", q.source, q.s, q.a, "primary", np.array(q.x), q.t, q.width
    for q in read("ternary", "inputs"):
        if "R" in q["sys"]:
            continue
        yield (
            "fluoride",
            q["source"],
            q["sys"],
            "F",
            q["event"],
            np.array([float(q[k]) for k in "abc"]),
            float(q["T"]),
            float(q["width"] or np.nan),
        )
    for q in read("dixon", "inputs"):
        if q["event"] != "liquidus":
            continue
        u = np.array([float(q[k]) for k in CATS])
        s = "".join(k for i, k in enumerate(CODE) if u[i])
        yield (
            "Dixon",
            q["table"],
            s,
            "F",
            q["mode"],
            u[u > 0],
            float(q["T"]),
            float(q["width"] or np.nan),
        )
    for k, u in [
        ("mass", host(U10)),
        ("rounded", np.array([26.3, 10.5, 53.2, 10]) / MASS),
    ]:
        yield (
            "INL",
            k,
            CODE,
            "F",
            "endset",
            u / u.sum(),
            float(read("inl", "inputs")[0]["endset"]) + 273.15,
            np.nan,
        )


def tables():
    data = []
    for dataset, source, s, a, label, x, t, w in observations():
        assert abs(np.sum(x) - 1) < 1.0e-9
        for tag, law in POOL.items():
            v, who, y = point(s, a, x, law)
            data.append(
                [
                    tag,
                    dataset,
                    source,
                    s,
                    a,
                    label,
                    *[x[s.index(j)] if j in s else 0.0 for j in CODE],
                    t,
                    w,
                    v,
                    v - t,
                    (v - t) / w,
                    who,
                    y,
                ]
            )
    save(
        "mixtures",
        "law block source system anion event Li Na K Cs observed width calculated error units solid y",
        data,
    )
    grid = []
    for tag, law in POOL.items():
        for c in np.linspace(0, 0.2, 201):
            t, who, y = point(CODE if c else "LNK", "F", host(c) if c else HOST, law)
            grid.append([tag, c, c * MASS[-1] / (host(c) @ MASS), t, who, y])
    save("quaternary", "law fraction mass T solid y", grid)


T = 900.0
P = 0.520
W = 0.018
U = 0.043
HOST = np.array([0.465, 0.115, 0.420])

# Table 1. Two interpretations of the overlapping Cp intervals.
GAS = [
    (
        -366200.0,
        243.21,
        [
            (298.15, 36.758, 0.001555, -123050.0),
            (392.0, 37.207, 7.9166e-4, -146080.0),
            (567.0, 37.379, 5.9e-4, -164480.0),
            (982.0, 37.414, 5.66e-4, -175820.0),
        ],
    ),
    (
        -893750.0,
        354.1,
        [
            (298.15, 82.793, 4.96e-4, -271360.0),
            (440.0, 83.089, 4.638e-5, -290470.0),
            (838.0, 83.142, 9.575e-7, -300490.0),
            (2500.0, 83.129, 3.415e-6, -258430.0),
            (3603.0, 83.142, 3.6776e-7, -283300.0),
        ],
    ),
]


def vapor(i, t, protocol):
    h, s, c = GAS[i]
    if protocol == "first":
        c = c[:1]
    elif protocol != "piecewise":
        raise ValueError(protocol)
    for j, (start, a, b, d) in enumerate(c):
        if t <= start:
            break
        end = t if j + 1 == len(c) else min(t, c[j + 1][0])
        dh, ds = increments(end, start, a, b, d)
        h += dh
        s += ds
    return h - t * s


def increments(t, start, a, b, d):
    dh = a * (t - start) + b * (t * t - start * start) * 0.5 - d * (1 / t - 1 / start)
    ds = a * np.log(t / start) + b * (t - start) - d * (1 / t**2 - 1 / start**2) * 0.5
    return dh, ds


def pure_pressure(protocol):
    if protocol == "thesis":
        return np.array([36.0, 0.0])
    row = next(q for q in read("dixon_standard", "inputs") if q["phase"] == "Cs_l")
    assert all(float(row[k]) == 0 for k in ("b", "c", "d", "e"))
    dh, ds = increments(T, 298.15, float(row["a"]), 0.0, 0.0)
    g = (float(row["H"]) + dh) - T * (float(row["S"]) + ds)
    return 1.0e5 * np.exp(
        [(k * g - vapor(k - 1, T, protocol)) / (R * T) for k in (1, 2)]
    )


def pressures():
    out = []
    for tag, law in POOL.items():
        a = np.exp(liquid(law, CODE, "F", host(U), T)[-1] / (R * T))
        for pr in ("piecewise", "first", "thesis"):
            m, d = pure_pressure(pr)
            for n in [0] if pr == "thesis" else [0, 1, 2]:
                v = m * a + n * d * a**2

                def infer(p):
                    return 2 * p / (m + np.sqrt(m * m + 4 * n * d * p))

                req = [R * T * np.log(infer(p) / U) for p in [P - W, P, P + W]]
                out.append(
                    [
                        tag,
                        pr,
                        n,
                        U,
                        a,
                        a / U,
                        R * T * np.log(a / U),
                        *req,
                        m,
                        d,
                        m * a,
                        d * a * a,
                        v,
                        v - P,
                        (v - P) / W,
                    ]
                )
    save(
        "pressure",
        "law ref multiplier fraction activity gamma muE needed_low needed needed_high P1 P2 mono dimer pressure error units",
        out,
    )


if __name__ == "__main__":
    section_scores()
    tables()
    pressures()
