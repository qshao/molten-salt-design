"""Rebuild the SI sensitivity calculations for KCl saturation in LiCl–KCl."""

import json
import numpy as np
from scipy.optimize import brentq, linprog
from revision import dest, save
from saltbounds.thermo import D, J
from saltbounds.properties import Family, Form
from saltbounds.scenarios import Example
from saltbounds.decisions import interval
from saltbounds.data import observations
from saltbounds.slope import shared_heat
from saltbounds.fusion_tests import heating_path
from saltbounds.thermal_path import fusion

obs = observations()
drop11 = {key: v for key, v in obs.items() if key != "B11"}


def temperature_tests():
    """Enclose each offset bin before testing both solid saturation conditions."""
    rows = []
    for train in (obs, drop11):
        for d in map(D, ("-.2", "-.1", "0", ".1", ".2")):
            shifted = {k: (x, t + d) for k, (x, t) in train.items()}
            f = Family("shared", mesh=100, train=shifted, temperature_width="1.80")
            upper = interval(train, "1.80")[1] + d
            margins = [f.bounds(f.dr(".5824", s, upper))[0] for s in (0, 1)]
            assert all(m > J(D(".00079")) for m in margins)
            rows.append(
                dict(
                    count=len(train),
                    center=float(d),
                    upper=float(upper),
                    K_lower=float(margins[0].a),
                    Li_lower=float(margins[1].a),
                )
            )
        f = Family(
            "shared",
            mesh=200,
            train=train,
            temperature_width="1.90",
            probe=".5825",
            onset=interval(train, "1.9"),
        )
        res = linprog(np.zeros(f.size), **f.constraints(True))
        assert res.success
        rec = Example(f, res.x).check(train)
        assert max(rec["final_max"], rec["early_max"]) < 1.90
    save("temperature_offset", rows)


def alternative_kcl():
    # The lower pellet limit lies below the original lower limit.
    alt = D("73.63") - D(".54") * D(".051287") + D("2.87") * D(".073597")
    nominal = D("75.03") - D(".44") * D(".051287") - D(".08") * D(".073597")
    assert alt - D("1.35") < nominal - D("1.63")
    upper = alt + D("1.35")
    f = Family("shared", mesh=200)
    f.constrain_invariant(".5822", ".5832", interval(obs)[1])
    f.rows.append(Form(-J((upper - nominal) / D("1.63")), (), (1, 0)))
    f.A = np.array([f.vector(row) for row in f.rows])
    f.b = np.array([-float(row.const.mid) for row in f.rows])
    lo, hi = f.bounds(f.molar(".582"))
    save(
        "pellet",
        [
            dict(
                K_pellet=float(alt),
                K_capsule=float(nominal),
                K_upper=float(upper),
                H_lo=float(lo.a),
                H_hi=float(hi.b),
            )
        ],
    )


def factor_examples():
    rows = []
    for limit, probe in [(12, None), (24, ".5827")]:
        f = Family(
            "shared",
            mesh=200,
            limit=limit,
            onset=interval(obs) if probe else None,
            probe=probe or ".5824",
        )
        x = 0.582
        k = np.r_[1.0, np.diff(np.minimum(np.array(f.grid, float), x))]
        obj = np.r_[k, k * 1000 / 900, 0.0, 0.0]
        r = linprog(obj, **f.constraints(True))
        assert r.success
        e = Example(f, r.x)
        g = 1 + x * (1 - x) * np.interp(x, e.grid, e.k[0] + 1000 / 900 * e.k[1])
        checked = e.check()
        assert g < 2 and (not probe or checked["early_max"] < 2)
        rows.append(dict(L=limit, arrests=bool(probe), Gamma=g, **checked))
    save("factor_sensitivity", rows)


def pairs():
    rows = []
    records = []
    cases = [
        ("original", {}),
        ("standards", dict(shift=True)),
        ("smooth", dict(minimum_drive=55)),
        ("offset", dict(temperature_width="1.9", probe=".5825", common_shifts=None)),
    ]
    for name, kw in cases:
        stats, rec = shared_heat(**kw)
        f = Family(
            "shared",
            mesh=200,
            train=drop11,
            probe=kw.get("probe", ".5824"),
            shift=kw.get("shift", False),
            temperature_width=kw.get("temperature_width"),
        )
        assert list(map(str, f.grid)) == rec["grid"]
        records.append(dict(case=name, options=kw, **rec))
        for v, row in zip(rec["pair"], stats):
            e = Example(f, v)
            check = e.check(drop11)
            assert check["early_max"] < float(f.temperature_width)
            xs = brentq(lambda x: e.drive(x, 830)[0], 0.33, 0.46)
            assert e.drive(xs, 830)[1] < 0
            h = fusion(0, 830)[1] + row["K_partialH"]
            slopes = np.array(v[:-2]).reshape(2, -1)[:, 1:]
            active = (np.abs(slopes) > 11.99) @ np.diff(e.grid)
            reversals = (slopes[:, :-1] * slopes[:, 1:] < 0).sum(axis=1)
            rows.append(
                dict(
                    case=name,
                    liquid=row["branch"],
                    TL=row["T"],
                    mu=row["K_drive_Jmol"],
                    solid_pct=row["solid_pct"],
                    x_sat=xs,
                    rms=check["final_rms"],
                    max_final=check["final_max"],
                    max_arrest=check["early_max"],
                    refK=v[-2],
                    refLi=v[-1],
                    dissolution=h,
                    final399=e.liquidus(0.399),
                    final401=e.liquidus(0.401),
                    first_Jg=heating_path(e, 0.595)["first_Jg"],
                    entropy_active=active[0],
                    heat_active=active[1],
                    entropy_reversals=reversals[0],
                    heat_reversals=reversals[1],
                )
            )
    save("saturation", rows)
    (dest / "saturation_curves.json").write_text(json.dumps(records, indent=1) + "\n")


if __name__ == "__main__":
    temperature_tests()
    alternative_kcl()
    factor_examples()
    pairs()
