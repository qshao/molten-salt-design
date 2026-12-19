"""Coupled secondary tests. Keep the nominal and uncertain composition cases separate."""

import numpy as np
from base28 import save, metrics, SCORE
from junctions28 import candidate, HEAT, associated, original
from binary import inherited
from caloric import drop, dataset
from bench import calc, topology, SCORE_FIELDS, DETAIL_FIELDS, JUNCTION_FIELDS
from solid import make as crystal
from evidence import markers
from rb_cycle import jan, KAYLOR, ANCHOR
from rb_cross import H298_RB
from phase_reference import absolute, fusion
from drop_heat import points
from assembly import ht
from lattice import reaction, old

PRIMARY = (
    ("legacy", "equal", "pim_trans"),
    ("legacy", "noise", "screen_axial"),
    ("vector", "noise", "screen_axial"),
    ("vector", "space", "screen_axial"),
    ("mixed", "charge", "screen_axial"),
    ("root", "charge", "screen_axial"),
    ("root", "space", "alpha_axial_-1"),
    ("budget", "charge", "screen_axial"),
    ("root", "noise", "volume_axial"),
)


def alternatives(j):
    for law, rule, mode in PRIMARY:
        if j == 3 and (rule == "space" or law == "root" and rule == "noise"):
            continue

        def build(ref, middle):
            return candidate(j, law, rule, mode, ref, middle)

        for ref in ("SP", "D", "Sprouster2022", "Capelli2018") if j == 4 else ("SP",):
            for middle in (
                ["carry", "D", "D_match"]
                if ref == "D"
                else ["carry", "fixed"]
                if ref == "SP"
                else ["carry"]
            ):
                yield law, rule, mode, build(ref, middle), middle
            if ref in ("SP", "D"):
                for method in ["PS", "MP25"]:
                    yield (
                        law,
                        rule,
                        mode,
                        crystal(build(ref, "carry"), method, "keepH", j == 4),
                        method,
                    )


def main():
    rows = []
    det = []
    pts = []
    lower = []
    refs = []
    for j in [3, 4]:
        for law, rule, mode, e, middle in alternatives(j):
            prefix = [j, law, rule, mode, e.ref, middle]
            a, b = calc(e)
            rows.extend([prefix + r for r in a])
            det.extend([prefix + r for r in b])
            v = topology(e)
            pts.extend([prefix + r for r in v])
            if j == 4:
                lower.extend([prefix + r for r in associated(e, v)])
            if j == 3 and middle == "carry":
                refs.extend([prefix + r for r in original(e, True)])
    head = "j law rule mode ref middle "
    save("main_phases", head + SCORE_FIELDS, rows)
    save("main_points", head + DETAIL_FIELDS, det)
    save("main_reactions", head + JUNCTION_FIELDS, pts)
    save("lower", head + "xLi event y width type T dT scaled", lower)
    save(
        "main_barton", head + "xLi nominal y pred nom_pred err nom_err read_error", refs
    )
    a = []
    b = []
    raw = []
    for m in markers():
        if m[0] == "D2a":
            x = 1 - m[4]
            z = ht.prior(4, x, 1024.15)[1]
            raw.append([x, m[5], z, z - m[5], m[8], m[9]])
    save("D2a", "xLi y old error low high", raw)
    for j in (3, 4):
        for law in list(HEAT) + ["old"]:
            e = candidate(j, law) if law != "old" else inherited(j, "old", "base")
            for ref in ["SP"] if j == 3 else ["SP", "D"]:
                z = drop(e, ref)
                for r in z:
                    b.append([j, law, ref] + r)
                w = np.array(z)
                i = np.argmax(abs(w[:, -1]))
                a.append(
                    [
                        j,
                        law,
                        ref,
                        *metrics(w[:, -2]),
                        *metrics(w[:, -1]),
                        w[i, 0],
                        w[i, -1],
                    ]
                )
    save(
        "caloric",
        "j law ref "
        + SCORE
        + " "
        + " ".join("z_" + k for k in SCORE.split())
        + " x_worst signed_width",
        a,
    )
    save("drop_points", "j law ref xLi y width pure pred err z", b)


def path(j, x, ref, t):
    # From pure crystals at 298.15 K to pure liquids at the reported temperatures.
    # SP is a sensitivity only, using formal fusion extrapolation.
    if ref == "tabulated":
        a = jan()[1](ANCHOR) + 64.183 * (t - ANCHOR)
        if j == 3:
            # Kaylor range ends at 1199.0. Use same linear continuation as liquid model.
            r = 4.184 * np.interp(ANCHOR, *KAYLOR.T) - H298_RB
            b = r + ht.PURE[3] * (t - ANCHOR)
        else:
            b = 62800.0 + 74.057 * (t - 1000.0)
    elif ref == "D":
        assert j == 4
        a = absolute("Li_l", t)[1] - absolute("Li_s", 298.15)[1]
        b = absolute("Cs_l", t)[1] - absolute("Cs_s", 298.15)[1]
    elif ref == "SP":
        a = fusion(0, 298.15)[1] + ht.PURE[0] * (t - 298.15)
        b = fusion(j, 298.15)[1] + ht.PURE[j] * (t - 298.15)
    else:
        raise ValueError(ref)
    return x * a + (1 - x) * b


def absolute_check():
    knots = []
    raw = []
    summary = []
    for j in (3, 4):
        tb, th = ht.REF[j]
        for x, *_ in dataset(j):
            t, h, b, n = points(j, x)
            # Independent consistency contrast when th lies inside measured range.
            for ref in ["SP", "tabulated"] if j == 3 else ["SP", "tabulated", "D"]:
                if min(t) <= th <= max(t):
                    v = np.array([np.interp(th, t, u) for u in np.eye(len(t))])
                    p = path(j, x, ref, th)
                    w = ht.prior(j, x, th)[1]
                    d = p + w - h @ v
                    knots.append(
                        [
                            j,
                            x,
                            ref,
                            th,
                            p,
                            w,
                            h @ v,
                            d,
                            d / (2 * min(x, 1 - x)),
                            np.linalg.norm(b * v),
                            np.linalg.norm(b * v / np.sqrt(n)),
                            sum(abs(b * v)),
                        ]
                    )
                for law in ["old", "legacy", "root", "vector"]:
                    e = (
                        candidate(j, law)
                        if law != "old"
                        else inherited(j, "old", "base")
                    )
                    q = path(j, x, ref, t)
                    a = e.excess(np.array(x))(t)[1]
                    v = q + a - h
                    for k, y in enumerate(t):
                        raw.append(
                            [
                                j,
                                x,
                                ref,
                                law,
                                y,
                                h[k],
                                b[k],
                                n[k],
                                q[k],
                                a[k],
                                v[k],
                                v[k] / b[k],
                            ]
                        )
                    # A common intercept cannot make two disjoint intervals overlap.
                    # Pairwise separation divided by summed widths gives sharp threshold.
                    zz = (v[:, None] - v) / (b[:, None] + b)
                    i, k = np.unravel_index(zz.argmax(), zz.shape)
                    for solid in ["separate", "PS", "SP"] + (["D"] if j == 4 else []):
                        r = 0.0
                        if solid == "PS":
                            r = reaction(j, 298.15, "PS")[1]
                        elif solid != "separate":
                            r = old(j, 298.15, solid)[1]
                        off = r * 2 * min(x, 1 - x)
                        u = v - off
                        idx = np.argmax(abs(u / b))
                        summary.append(
                            [
                                j,
                                x,
                                ref,
                                law,
                                solid,
                                off,
                                *metrics(u),
                                *metrics(u / b)[::4],
                                t[idx],
                                u[idx],
                                u[idx] / b[idx],
                                (v - b).max(),
                                (v + b).min(),
                                zz[i, k],
                                t[i],
                                t[k],
                            ]
                        )
    save(
        "absolute_at_anchor",
        "j xLi ref T pure Hmix y needed per_compound sd sem box",
        knots,
    )
    save("absolute_points", "j xLi ref law T y sd n pure Hmix delta z", raw)
    save(
        "absolute_tests",
        "j xLi ref law solid offset "
        + SCORE
        + " rms_z peak_z T signed signed_z offset_min offset_max offset_floor T1 T2",
        summary,
    )


if __name__ == "__main__":
    main()
    absolute_check()
