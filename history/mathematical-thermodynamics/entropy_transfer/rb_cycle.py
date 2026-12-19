"""Closed enthalpy path, independent of any liquid entropy and ordering law."""

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from base28 import save, IN, read
from phase_reference import fusion
from lattice import reaction, old
import heavy_transfer as ht

X = 0.43
PER = 70.7 * 4.184
ANCHOR = 1171.15
FUS = 748.15
MAXT = 1151.15
MINT = 770.15
PURE = X * ht.PURE[0] + (1 - X) * ht.PURE[3]
HX = ht.prior(3, X, ANCHOR)[1]
KAYLOR = np.loadtxt(IN / "kaylor.csv", delimiter=",", skiprows=1, usecols=(0, 2))
LIMITS = ("zero", "SP", "JARVIS", "MP25", "PS", "D_like")


def mixture(t, solid=False):
    """Historical regression in J/mol of neutral component salts."""
    z = t - 273.15
    if solid:
        return PER * (-1.1 + 0.1849 * z + 2.45e-5 * z * z)
    return PER * (-22.9 + 0.3969 * z - 8.1e-5 * z * z)


def cp(t, solid=False, printed=True):
    z = t - 273.15
    if solid:
        return PER * (0.1849 + 4.9e-5 * z)
    return PER * (0.3969 - (0.000161 if printed else 0.000162) * z)


def jan():
    z = read("lif_janaf", IN)

    def make(kind):
        t, h, c = np.array(
            [
                [float(r[k]) for k in ("T", "H_kJ_mol", "Cp")]
                for r in z
                if r["phase"] == kind
            ]
        ).T
        return CubicHermiteSpline(t, h * 1000, c, extrapolate=False)

    return make("solid"), make("liquid")


def vector(name, t):
    """Reaction of separate fluoride crystals to compound per mole of salts."""
    if name == "zero":
        return np.zeros(3)
    if name == "SP":
        return old(3, t)
    if name == "D_like":
        # A stress of the size of the Cs low-T compound energy.
        return old(4, t, "D")
    return reaction(3, t, name)


def sp(t):
    """Pure liquids at T_h minus unmixed solids at t."""
    return (X * fusion(0, t) + (1 - X) * fusion(3, t))[1] + PURE * (ANCHOR - t)


def anchors():
    """Calorimetry route A avoids any extrapolation of solid regressions."""
    solid, liquid = jan()
    rb = KAYLOR[KAYLOR[:, 0] > 1000]
    val = np.interp(ANCHOR, *rb.T)
    for t, h in KAYLOR[KAYLOR[:, 0] < 700]:
        pure = X * (liquid(ANCHOR) - solid(t)) + (1 - X) * 4.184 * (val - h)
        yield "tabulated", t, pure
        yield "SP", t, sp(t)
    yield "fusion", FUS, sp(FUS)


def cycle():
    target = mixture(ANCHOR)
    extra = target - mixture(MAXT)
    records = []
    for key, t, pure in anchors():
        low = mixture(t, True)
        delta = target - low
        ds = mixture(FUS, True) - low
        dh = target - mixture(FUS)
        lf = mixture(FUS) - mixture(FUS, True)
        assert abs(ds + dh + lf - delta) < 1.0e-8
        # Formation enthalpy of the mixture's solid assemblage, per mole of sample
        need = pure + HX - delta
        for name in LIMITS:
            g, h, _ = vector(name, t)
            # Hypothetical complete conversion of limiting Li to 1:1 solid.
            # Effective energy is 0 if the solid is above the reference tie line.
            for mode in ("full", "stable"):
                if mode == "stable" and (g <= 0 or name == "zero"):
                    continue
                hf = 2 * X * h if mode == "full" else 0.0
                gap = delta - (pure + HX - hf)
                observed = mixture(MAXT) - mixture(MINT)
                # Maximum operating width applied only to measured liquid window.
                # Include two separate bridge continuations, never treat as measurements.
                rem = max(0.0, abs(gap) - 0.10 * observed)
                worst_both = max(0.0, abs(gap) - 0.10 * (ds + dh))
                records.append(
                    [
                        key,
                        t,
                        name,
                        mode,
                        g,
                        h,
                        pure,
                        delta,
                        need,
                        need / (2 * X),
                        hf,
                        gap,
                        HX + gap,
                        lf - gap,
                        gap / observed,
                        rem,
                        worst_both,
                        extra,
                    ]
                )
    save(
        "cycle",
        "route low_T solid convention Gform Hform pure_delta observed_delta Hsolid_needed Hform_needed Hsolid gap Hmix_needed fusion_needed fraction_measured after10_liq after10_both extra_high",
        records,
    )


def contrast_edges():
    """How much do unobserved bridges alter the required solid or liquid value?"""
    a = KAYLOR[KAYLOR[:, 0] < 700][-1, 0]
    pure = next(p for k, t, p in anchors() if t == a and k == "tabulated")
    # From the observed endpoints, no extrapolation except high bridge to Th.
    measured = mixture(MAXT) - mixture(MINT)
    f = PER * 55
    low = mixture(FUS, True) - mixture(a, True)
    rows = []
    for tail, extra in [
        ("flat", cp(MAXT, printed=False) * (ANCHOR - MAXT)),
        ("pure", PURE * (ANCHOR - MAXT)),
        ("curve", mixture(ANCHOR) - mixture(MAXT)),
    ]:
        for name in LIMITS:
            g, h, _ = vector(name, a)
            hf = 2 * X * h
            # Predicted full path for the compound scenario, upper rise
            # across the entire unresolved interval (including latent heat).
            budget = pure + HX - hf
            missing = budget - extra - measured
            # If H of equilibrium increases between the chosen endpoints,
            # a necessary condition to fit a known latent heat or a proposed lower bound.
            rows.append(
                [
                    a,
                    tail,
                    name,
                    hf,
                    budget,
                    extra,
                    measured,
                    missing,
                    f,
                    missing - f,
                    (missing - f) / (MINT - a),
                    missing - f - low,
                    missing - f + 0.1 * measured,
                    mixture(MINT) - mixture(a, True),
                ]
            )
    save(
        "bridge",
        "low_T tail solid Hsolid total tail_delta liquid_delta bridge latent sensible sensible_mean low_to_melt_removed room10 OR_bridge",
        rows,
    )


def anchored_heat():
    """Required 43:57 total liquid enthalpy rise under an assumed fusion event."""
    rows = []
    for name in LIMITS:
        g, h, _ = vector(name, FUS)
        for z in (0.0, 0.86):
            if z == 0 and name != "zero" or z > 0.0 and name == "zero":
                continue
            for tag, f in [
                ("printed", 55 * PER),
                ("extrapolated", mixture(FUS) - mixture(FUS, True)),
            ]:
                d = sp(FUS) + HX - z * h - f
                rows.append(
                    [
                        name,
                        tag,
                        z * h,
                        d,
                        d / (ANCHOR - FUS),
                        d / (ANCHOR - FUS) - PURE,
                        (mixture(ANCHOR) - mixture(FUS)) / (ANCHOR - FUS),
                        d - PURE * (ANCHOR - FUS),
                    ]
                )
    save(
        "rb_required",
        "solid fusion Hsolid delta mean excess observed integrated_CpE",
        rows,
    )


if __name__ == "__main__":
    cycle()
    contrast_edges()
    anchored_heat()
