"""Recompute the five Gibbs surfaces and bounds on ideal association from archived inputs."""

import sys
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from zipfile import ZipFile
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
results = root / "results"


def association():
    import common_law
    import interval_tilt
    from interval_associates import verify
    from tightened import trial

    interval_tilt.iv.dps = 45
    ledger = pd.read_csv(
        results / "order_decisions.csv", index_col="id", float_precision="round_trip"
    )
    flags = dict(
        selected="ordered",
        full_A="included_in_article",
        full_B="included_with_SP_diagram",
    )

    def observation_rows(k, label):
        if label == "eutectic":
            return ledger.iloc[:0]
        if label.startswith("omit_"):
            return ledger[
                (ledger.system == k) & ledger.ordered & (ledger.index != label[5:])
            ]
        return ledger[(ledger.system == k) & ledger[flags[label]]]

    # Both the numerical search and its independent interval check must see
    # exactly the same observations. Each subset has a distinct cache key.
    common_law.readings = interval_tilt.readings = observation_rows
    records, weights = [], []
    for k, alt in [("NC-F", "Lipkina calc"), ("NR-F", "Oak Ridge meas")]:
        omitted = ["omit_" + j for j in observation_rows(k, "selected").index]
        for label in ["eutectic", "selected", "full_A", "full_B", *omitted]:
            if label == "full_B" and k == "NR-F":
                continue
            tol = 30 if k == "NC-F" and label.startswith("full") else 10
            variants = [("reference", 0, 0)]
            if label in flags:
                variants.append(("reference", 0.002, 2000))
            if label == "selected":
                variants.append((alt, 0, 0))
            for anchor, dx, dh in variants:
                args = k, anchor, label, tol, dx, dh, "local" if dx else "none"
                case = SimpleNamespace(
                    **dict(
                        zip(
                            ["k", "anchor", "ledger", "tol", "dx", "dh", "background"],
                            args,
                        )
                    )
                )
                case_id = len(records)
                for n in range(1, 25):
                    status, _, w = trial(n, args)
                    if status == "open":
                        break
                    assert status == "excluded", status
                    case.N = n
                    terms = pd.DataFrame(
                        [dict(row=key, weight=str(val)) for key, val in w.items()]
                    )
                    margin = verify(case, terms)
                    assert margin > 0
                    weights.append(terms.assign(case=case_id, N=n, margin=margin))
                assert status == "open"
                records.append(
                    dict(
                        case=case_id,
                        system=k,
                        source=label,
                        nobs=len(observation_rows(k, label)),
                        tol=tol,
                        eutectic=anchor,
                        dx=dx,
                        dh=dh,
                        excluded_through=n - 1,
                        first_unresolved=n,
                    )
                )
    pd.concat(weights).to_csv(results / "association_weights.csv", index=False)
    tab = pd.DataFrame(records)
    print(tab.to_string(index=False))
    tab.to_csv(results / "association_limits.csv", index=False)
    omit = tab[tab.source.str.startswith("omit_")]
    assert len(omit) == 26
    for k, name, bound in [("NC-F", "omit_57", 2), ("NR-F", "omit_O6", 3)]:
        group = omit[omit.system == k]
        assert group.loc[group.excluded_through.idxmin(), "source"] == name
        assert group.excluded_through.min() == bound
    assert tab[~tab.source.str.startswith("omit_")].excluded_through.tolist() == [
        2,
        3,
        2,
        3,
        20,
        8,
        16,
        8,
        2,
        19,
        10,
        10,
        19,
        10,
    ]


def forward():
    from cage import candidate
    from phase import solve, cp0, caloric, LIQUIDS
    from identities import compare, shapes, heat_capacity
    from verify import interval_test
    from enclosed import out, check
    from alternate import anchors
    import inversion

    assert anchors("NC-F")["Lipkina calc"] == (0.248, 887.0)
    assert anchors("NR-F")["Oak Ridge meas"] == (0.27, 948.15)
    from joint import hot
    from junction import cold_shape, pure

    field = inversion.candidate
    H = field.latent - inversion.Lpure
    c, Te = inversion.c, inversion.Te
    slope = inversion.P.deriv()(c) + (field.latent / inversion.L - 1) * (
        inversion.ha - inversion.hb
    )
    u = c + c * (1 - c) * slope / H
    coeff = (1 - c) / c * ((1 - u) / u) ** (1 / field.exponent)
    b = field.target() - cold_shape(c, field.latent, field.exponent)[2]
    ratio = pure("LiCl", Te)[1] / pure("KCl", Te)[1]
    np.testing.assert_allclose(
        [H, coeff, b, ratio, *hot(25)],
        [
            -6336.7613,
            0.75283831,
            -75019.719,
            0.84166525,
            -14374.433,
            -2854.888,
            1482.788,
        ],
        rtol=3e-7,
    )
    inversion.verification(field)
    audit = pd.read_csv(inversion.out / "junction_integral.csv").iloc[-1]
    assert audit.root < 1.0e-7 and audit.quadrature < 1.0e-11
    audit.to_frame().T.to_csv(results / "thermal_integral.csv", index=False)

    readings = pd.read_csv(results / "dft_readings.csv")
    boxes = (
        pd.read_csv(out / "boxes.csv")
        .query("rule=='variance' and n==8192")
        .set_index("system")
    )
    cs = interval_test()
    boxes.loc["NC-F", ["gamma", "minA", "minB"]] = [
        cs["gamma_lower"],
        cs["NaF_heat_lower"],
        cs["CsF_heat_lower"],
    ]
    curves, stability, heat = [], [], []
    for k, p in LIQUIDS.items():
        r = readings[readings.system == k]
        np.testing.assert_allclose(
            solve(k, r.x.to_numpy(), candidate)[0], r.candidate, rtol=0, atol=1e-6
        )
        checks = compare(k, candidate)
        branch, curve = shapes(k, candidate)
        assert max(v["other"] for v in branch) < 0
        curves.append(curve)
        b = boxes.loc[k]
        if k != "NC-F":
            actual = check(k, 8192, 2, "variance")
            for key in ["gamma", "minA", "minB", "cp"]:
                np.testing.assert_allclose(actual[key], b[key], rtol=1e-8, atol=1e-8)
        stability.append(
            dict(
                **checks,
                lower_T=p["T_min"],
                factor=b.gamma,
                heat_A=b.minA,
                heat_B=b.minB,
                bends_A=branch[0]["inflections"],
                bends_B=branch[1]["inflections"],
            )
        )
        if k.startswith("LK"):
            heat.append(caloric(k, candidate))
    pd.concat(curves).to_csv(results / "molecular_curves.csv", index=False)
    df = pd.DataFrame(stability)
    print(df.to_string(index=False))
    assert df.factor.min() > 0.238 and df[["heat_A", "heat_B"]].min().min() > 1700
    assert df.GD.max() < 1e-9 and df.partial.max() < 1e-5
    assert boxes.loc["LK-Cl", "cp"] > 61
    df.to_csv(results / "molecular_stability.csv", index=False)
    enthalpy = pd.concat(heat)
    enthalpy["within"] = enthalpy.err.abs() <= enthalpy.width
    assert len(enthalpy) == 28 and enthalpy.within.sum() == 27
    assert round(enthalpy.loc[~enthalpy.within, "err"].item()) == 1462
    enthalpy.to_csv(results / "molecular_heats.csv", index=False)
    cp = heat_capacity(candidate)
    assert cp.in_sd.sum() == 5 and round(np.mean(cp.residual**2) ** 0.5, 2) == 0.88
    cp.to_csv(results / "molecular_cp.csv", index=False)
    x = np.array([0.593])
    t = np.linspace(solve("LK-Cl", x, candidate)[0].item(), 1100, 2001)
    # Enthalpy balance on one mole of homogeneous salt, fixed x and pressure.
    high = np.linspace(803.15, 1000.0, 4097)
    f = candidate("LK-Cl", x)
    pure_heat = np.trapezoid(cp0(x, high), high)
    extra = np.trapezoid(f(high).Cp, high)
    delta_h = np.diff(f(high[[0, -1]]).H).item()
    np.testing.assert_allclose(extra, delta_h, rtol=0, atol=0.001)
    assert np.round([pure_heat, extra, pure_heat + extra], -1).tolist() == [
        13470,
        2610,
        16070,
    ]
    pd.DataFrame(
        [
            dict(
                x_LiCl=x.item(),
                start_K=high[0],
                end_K=high[-1],
                pure_Jmol=pure_heat,
                excess_Jmol=extra,
                change_Hmix_Jmol=delta_h,
                total_Jmol=pure_heat + extra,
            )
        ]
    ).to_csv(results / "liquid_heating.csv", index=False)
    val = cp0(x, t) + candidate("LK-Cl", x)(t).Cp
    assert round(t[val.argmax()]) == 959 and round(max(val), 1) == 100.2
    pd.DataFrame(dict(T=t, Cp=val)).to_csv(
        results / "molecular_cp_curve.csv", index=False
    )


if __name__ == "__main__":
    archive = root / "provenance/molten-cage.zip"
    if not archive.exists():
        archive = root.parent / archive.name
    with TemporaryDirectory() as tmp, ZipFile(archive) as cage:
        with ZipFile(BytesIO(cage.read("molten-shell.zip"))) as shell:
            shell.extractall(tmp)
        for file in cage.namelist():
            if file.endswith((".csv", ".py")):
                cage.extract(file, tmp)
        sys.path.insert(0, str(Path(tmp) / "molten-cage"))
        forward()
        association()
