"""Common temperature series for all manuscript tables and figures."""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
salts = {
    "LK-Cl": "LiCl--KCl",
    "LK-F": "LiF--KF",
    "NC-Cl": "NaCl--CsCl",
    "NC-F": "NaF--CsF",
    "NR-F": "NaF--RbF",
}
models = ["DFT-SEAM", "SEAM", "SP", "FTsalt"]


def measurements():
    df = pd.read_csv(OUT / "ordered_readings.csv", dtype={"id": str})[
        ["id", "system", "study", "x", "solid", "observed"]
    ]
    assert df.id.is_unique and len(df) == 56
    for name, cols in [
        ("liquidus", ["SEAM", "SP", "FTsalt", "FT_min", "FT_max"]),
        ("dft_readings", ["candidate"]),
    ]:
        recorded = (
            pd.read_csv(OUT / (name + ".csv"), dtype={"id": str})
            .set_index("id")
            .loc[df.id]
        )
        assert recorded.system.tolist() == df.system.tolist()
        np.testing.assert_allclose(
            recorded[["x", "observed"]], df[["x", "observed"]], rtol=0, atol=1e-10
        )
        df[cols] = recorded[cols].to_numpy()
    df.rename(columns={"candidate": "DFT-SEAM"}, inplace=True)
    assert df.groupby("system").size().to_dict() == dict(
        zip(salts, [14, 10, 6, 12, 14])
    )
    assert set(df[df.system == "NC-F"].study) == {"Lipkina"} and set(
        df[df.system == "LK-Cl"].study
    ) == {"Basin"}
    assert not set(df.id) & {"O2", "O3", "O4", "442"}
    for (k, solid), part in df.groupby(["system", "solid"]):
        assert np.all(
            np.diff(
                part.sort_values(
                    "x", ascending=salts[k].split("--")[0] == solid
                ).observed
            )
            > 0
        )
    return df


def summary(df):
    rows = []
    for k in [*salts, "all"]:
        group = df if k == "all" else df[df.system == k]
        for m in models:
            err = (group[m] - group.observed).abs()
            rows.append(
                dict(
                    system=k,
                    model=m,
                    n=len(err),
                    RMS=np.sqrt(np.mean(err**2)),
                    maximum=err.max(),
                    worst_id=group.loc[err.idxmax(), "id"],
                )
            )
    return pd.DataFrame(rows)


def print_tables(df):
    tables = []
    source = (
        pd.read_csv(OUT / "ordered_readings.csv", dtype={"id": str})
        .set_index("id")
        .source
    )
    codes = {"ORNL_open": "O", "ORNL_filled": "F"}
    for page, keys in enumerate([list(salts)[:3], list(salts)[3:]]):
        tables.extend(
            [
                r"\clearpage",
                r"\section{Measured and calculated liquidus temperatures"
                + (" (continued)" if page else "")
                + "}",
                r"\bt",
                r"\captionof{table}{Temperatures in K for the mixtures in Table S6. The first salt has mole fraction $x$. The final column gives the DFT-SEAM~(ours) temperature minus the measured temperature. Values are rounded after calculation.}",
                r"\begin{tabular}{@{}llrrrrr@{}}\toprule",
                r"Mixture & Crystal & $x$ & Measured & DFT-SEAM~(ours) & SEAM~(ours) & Difference\\\midrule",
            ]
        )
        for k in keys:
            for j, (_, r) in enumerate(df[df.system == k].sort_values("x").iterrows()):
                mark = ""
                if k == "NR-F":
                    code = codes[source[r.id]] if r.study == "ORNL" else "H"
                    if r.id in ("O6", "446"):
                        code = "F,O6" if r.id == "O6" else "H,446"
                    mark = r"$^{\mathrm{" + code + "}}$"
                tables.append(
                    f"{salts[k] if j == 0 else ''} & {r.solid}{mark} & {r.x:.5f} & {r.observed:.2f} & {r['DFT-SEAM']:.2f} & {r.SEAM:.2f} & "
                    + f"{r['DFT-SEAM'] - r.observed:+.2f}"
                    + r"\\"
                )
            tables.append(r"\addlinespace[3pt]")
        tables.extend(
            [
                r"\bottomrule\end{tabular}\et",
                r"Both models use the same eutectic coordinates and pure salt functions. The measured temperatures, calculated values and individual deviations are available at full numerical precision in \texttt{results/paper\_temperatures.csv}.",
            ]
        )
    tables.append(
        r"In NaF--RbF, superscripts H, O and F denote Holm, open Oak Ridge symbols and filled Oak Ridge symbols, respectively. All NaF--CsF values are upper events from Lipkina et al. We assigned these events to final melting. Extra digits preserve the coordinates read from each graph."
    )
    return "\n".join(tables) + "\n"


if __name__ == "__main__":
    df = measurements()
    for m in models:
        df[m + "_error_K"] = df[m] - df.observed
    df.to_csv(OUT / "paper_temperatures.csv", index=False)
    summary(df).to_csv(OUT / "paper_summary.csv", index=False)
    (ROOT / "order_support.tex").write_text(print_tables(df))
