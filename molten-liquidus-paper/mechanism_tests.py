"""Sensitivity to constrained motion and thermal interpolation. Reconstruct association rows."""

import sys
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
results = root / "results"


from dataclasses import replace


def tests():
    from cage import candidate
    from phase import solve, cp0, LIQUIDS, drive, factor
    from network import entropy, config
    import inversion, interval_tilt as it, interval_associates as ia, common_law

    it.iv.dps = 45
    ledger = pd.read_csv(
        results / "order_decisions.csv", index_col="id", float_precision="round_trip"
    )
    common_law.readings = it.readings = lambda k, label: ledger[
        (ledger.system == k) & ledger.ordered
    ]
    args = ("NR-F", "reference", "selected", 10, 0, 0, "none")
    rows = []
    for key in ["O6_low", "446_high", "441_high", "O9_high", "444_low"]:
        vals = [float(v.mid) if hasattr(v, "mid") else v for v in ia.window(*args, key)]
        rows.append([key, *vals])
    windows = pd.DataFrame(
        rows, columns=["key", "i", "sign", "y", "u", "v_low", "v_high"]
    )
    print(windows.to_string(index=False))
    windows.to_csv(results / "association_example.csv", index=False)

    def check(k, model):
        p = LIQUIDS[k]
        x = np.unique(np.r_[np.linspace(1e-7, 1 - 1e-7, 1001), p["x_e"]])
        T = np.linspace(p["T_min"], 1300, 141)[:, None]
        g = model(k, x)(T)
        _, _, ha, hb = drive(k, x, T, g)
        mins = dict(Gamma=factor(g, x).min(), heat_A=ha.min(), heat_B=hb.min())
        if k == "LK-Cl":
            mins["min_cp"] = (cp0(x, T) + g.Cp).min()
        assert min(mins.values()) > 0, mins
        return mins

    def no_share(k, x):
        f = candidate(k, x)
        h = entropy(k, x, "shell", "binary")
        return lambda t: f(t) - h

    df = pd.read_csv(results / "paper_temperatures.csv")
    rows = []
    for k, d in df.groupby("system"):
        if k == "NC-F":
            continue
        print(k, config(k, "shell", "binary"))
        err = solve(k, d.x.to_numpy(), no_share)[0] - d.observed
        rows.append(
            dict(
                system=k,
                n=len(d),
                rms=np.mean(err**2) ** 0.5,
                worst=abs(err).max(),
                **check(k, no_share),
            )
        )
    sites = pd.DataFrame(rows)
    print(sites.to_string(index=False))
    sites.to_csv(results / "sharing_effect.csv", index=False)

    cp = pd.read_csv(results / "molecular_cp.csv")
    rows = []
    for scale in [933, 963, 993]:
        inv = inversion.Inversion(replace(inversion.candidate, theta2=scale))

        def variant(k, x):
            f = candidate(k, x)
            a = inv(k, x)
            b = inversion.Inversion()(k, x)
            return lambda T: f(T) + a(T) - b(T)

        k = "LK-Cl"
        x = np.array([0.593])
        f = variant(k, x)
        t = cp["T"].values
        rms = np.mean((cp0(x, t) + f(t).Cp - cp.obs) ** 2) ** 0.5
        t = np.linspace(803.15, 1000, 4097)
        q = np.trapezoid(cp0(x, t), t) + np.diff(f(t[[0, -1]]).H).item()
        np.testing.assert_allclose(q, np.trapezoid(cp0(x, t) + f(t).Cp, t), atol=0.001)
        t = np.linspace(650, 1300, 6501)
        val = cp0(x, t) + f(t).Cp
        rows.append(
            dict(
                scale=scale,
                rms=rms,
                heat=q,
                peak=t[val.argmax()],
                max_cp=val.max(),
                **check(k, variant),
            )
        )
    thermal = pd.DataFrame(rows)
    print(thermal.to_string(index=False))
    thermal.to_csv(results / "thermal_effect.csv", index=False)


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
        tests()
