"""Calculate the composition and enthalpy sensitivities on S25 and S26."""

from pathlib import Path
from tempfile import TemporaryDirectory
from io import BytesIO
from zipfile import ZipFile
import sys
import numpy as np
import pandas as pd
from scipy.integrate import quad
from calculator.historical import R
from bounds import window
from dft_liquidus import raw, a as radius_ratio

root = Path(__file__).resolve().parent
results = root / "results"
archive = root / "provenance/molten-cage.zip"
if not archive.exists():
    archive = root.parent / archive.name

df = pd.read_csv(results / "paper_temperatures.csv", dtype={"id": str}).set_index("id")
assert len(df) == 56
intervals = pd.read_csv(results / "selected_intervals.csv", dtype={"id": str})


def gain(y):
    return np.sum((y.SEAM - y.observed) ** 2 - (y["DFT-SEAM"] - y.observed) ** 2)


fraction = gain(df[df.system == "NC-F"]) / gain(df)
assert round(fraction * 100, 1) == 99.0
x = df.loc["55", "x"]
v, d = raw(x)
assert round(v + (1 - x) * d, 5) == 0.27406 and round(radius_ratio**21) == 196

records = []
for k, primary in [("NR-F", "O6"), ("NC-F", "55")]:
    sub = df[(df.system == k) & (df.solid == "NaF")]
    for width in [5, 10, 15, 30]:
        lo = sub.apply(
            lambda row: window(k, 0, row.x, row.observed - width, False), axis=1
        )
        assert lo.idxmax() == primary
        records.append(
            dict(
                system=k,
                width=width,
                id=primary,
                minimum_percent=100 * np.expm1(lo.max()),
            )
        )
        if width == 10:
            other = 100 * np.expm1(lo.drop(primary).max())
            assert round(other, 2) == (5.21 if k == "NR-F" else 8.33)
            if k == "NR-F":
                assert round(100 * np.expm1(lo[sub.study == "Holm"].max()), 2) == 0.18
allow = pd.DataFrame(records)
np.testing.assert_array_equal(
    allow.minimum_percent.round(2), [12.26, 10.22, 8.20, 2.26, 10.36, 8.71, 7.08, 2.25]
)
allow.to_csv(results / "activity_allowances.csv", index=False)

four = df[df.system != "NC-F"]


def scores(T):
    error = T - four.observed
    return [
        np.sqrt(np.mean(error**2)),
        error.abs().max(),
        (T - four["DFT-SEAM"]).abs().max(),
    ]


np.testing.assert_array_equal(np.round(scores(four.SEAM)[:2], 2), [5.28, 9.77])

with TemporaryDirectory() as tmp, ZipFile(archive) as cage:
    with ZipFile(BytesIO(cage.read("molten-shell.zip"))) as shell:
        shell.extractall(tmp)
        points = pd.read_csv(
            BytesIO(shell.read("molten-shell/results/mobility_points.csv")),
            dtype={"id": str},
        )
        rows = {}
        for case in [
            "nominal_variance",
            "nominal_variance_classical",
            "wide_variance",
            "narrow_variance",
        ]:
            T = points[points.model == case].set_index("id").loc[four.index, "T"]
            rows[case] = scores(T)
        scores_table = pd.DataFrame.from_dict(
            rows, orient="index", columns=["rms_K", "maximum_K", "change_K"]
        )
        np.testing.assert_array_equal(
            scores_table.round(3).values,
            [
                [5.233, 9.963, 0],
                [5.235, 9.957, 0.021],
                [5.018, 11.074, 2.041],
                [5.509, 9.602, 1.809],
            ],
        )
        scores_table.to_csv(results / "embedded_sensitivity.csv", index_label="case")
    for file in cage.namelist():
        if file.endswith((".csv", ".py")):
            cage.extract(file, tmp)
    sys.path.insert(0, str(Path(tmp) / "molten-cage"))
    from cage import candidate, baseline, LIQUIDS
    from phase import solve

    obs = df.loc["O5"]
    T = solve("NR-F", obs.x + np.array([-0.001, 0, 0.001]), candidate)[0]
    np.testing.assert_array_equal(np.round(T - obs.observed, 2), [-10.50, -9.96, -9.42])
    rows = []
    for k, count in [("NR-F", 2), ("NC-F", 1)]:
        series = intervals[(intervals.system == k) & (intervals.salt == "NaF")].iloc[
            : count + 1
        ]
        x = series.y.to_numpy()
        te = LIQUIDS[k]["T_e"]

        def log_a(f):
            p = f(np.full_like(x, te))
            return np.log(x) + p.f + (1 - x) * p.d

        sp = log_a(baseline(k, x, "published"))
        calc = log_a(candidate(k, x))
        lower = series.lo.to_numpy().copy()
        upper = series.hi.to_numpy().copy()
        for i in range(1, len(x)):
            z = x[i]
            f = candidate(k, np.array([z]))
            ref = baseline(k, np.array([z]), "published")

            def delta_h(T):
                a, b = f(np.array([T])), ref(np.array([T]))
                return (a.H - b.H + (1 - z) * (a.D - b.D)).item()

            def correction(T):
                return quad(lambda t: delta_h(t) / (R * t * t), te, T)[0]

            m = df.loc[series.id.iloc[i]]
            if k == "NR-F":
                assert round(delta_h(te), 2) == [9.85, 30.46][i - 1]
                assert (
                    round(correction(m["DFT-SEAM"]), 6) == [0.000058, 0.000257][i - 1]
                )
            lower[i] += correction(m.observed - 10)
            upper[i] += correction(m.observed + 10)
            span = np.log(z / x[i - 1])
            B = sp[i] - sp[i - 1]
            rows.append(
                [
                    k,
                    x[i - 1],
                    z,
                    max(0, (B + lower[i] - upper[i - 1]) / span),
                    (B + upper[i] - lower[i - 1]) / span,
                    B / span,
                    (calc[i] - calc[i - 1]) / span,
                ]
            )
    factors = pd.DataFrame(
        rows, columns=["system", "x1", "x2", "lower", "upper", "SP", "DFT-SEAM"]
    )
    np.testing.assert_array_equal(
        factors.iloc[:, 3:].round(3).values,
        [
            [2.282, 3.318, 0.893, 2.465],
            [0, 0.725, 0.908, 0.592],
            [0.850, 1.234, 0.978, 1.139],
        ],
    )
    factors.to_csv(results / "model_factors.csv", index=False)
print(
    "Verified activity bounds, thermal integration, composition shifts and embedded sensitivities on S25–S26."
)
