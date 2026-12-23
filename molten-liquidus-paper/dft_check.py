"""Check the electronic inputs, both transcriptions, and Tables 4 and S8–S9."""

from io import BytesIO
from hashlib import sha256
import json
from math import expm1, log
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

import dft_liquidus as model

root = Path(__file__).resolve().parent
data = root / "results"
archive = root / "provenance" / "molten-cage.zip"
if not archive.exists():
    archive = root.parent / archive.name
with ZipFile(archive) as cage:
    assert (
        cage.read("molten-cage/results/readings.csv")
        == (data / "dft_readings.csv").read_bytes()
    )
    assert (
        sha256(cage.read("molten-cage/results/liquidus.pdf")).hexdigest()
        == "363f4bf639b02c3320f26c280f1f1e676f8d27853e490a409f916b9891df3fd9"
    )
    shell = BytesIO(cage.read("molten-shell.zip"))

names = {
    "LK-Cl": "LiCl--KCl",
    "LK-F": "LiF--KF",
    "NC-Cl": "NaCl--CsCl",
    "NC-F": "NaF--CsF",
    "NR-F": "NaF--RbF",
}
rows = pd.read_csv(data / "dft_readings.csv", index_col="id")
ledger = pd.read_csv(data / "ledger.csv", index_col="id")
pd.testing.assert_frame_equal(rows[ledger.columns], ledger)
assert rows.index.is_unique and len(rows) == 114
full = rows.included_in_article
alternate = rows.included_with_SP_diagram
selected = full & ((rows.system != "NC-F") | (rows.study == "Lipkina"))
selected &= (rows.system != "LK-Cl") | (rows.study == "Basin")
assert selected.equals(rows.working) and selected.sum() == 60
assert full.sum() == alternate.sum() == 104 and (full ^ alternate).sum() == 20
assert rows.loc[full ^ alternate, "study"].eq("Deadmore").all()
decision = pd.read_csv(data / "order_decisions.csv", index_col="id")
assert decision.source_choice.equals(selected)
assert set(rows.index[selected & ~decision.ordered]) == {"O3", "O4", "442", "O2"}
selected = decision.ordered
assert selected.sum() == 56 and (selected <= rows.working).all()
pairs = pd.read_csv(data / "order_pairs.csv")
for panel in ("A", "B"):
    pair = pairs[pairs.panel == panel]
    assert pair.incompatible_below_10K.sum() == 9 and (pair.kind == "same x").sum() == 1
    assert not (
        pair["first"].isin(rows.index[selected])
        & pair["second"].isin(rows.index[selected])
    ).any()
paired = pd.read_csv(data / "order_paired.csv")
assert paired.min_gain_below10.min() == 8
assert (paired.min_change_SSE_K2 < 0).all() and (paired.max_change_SSE_K2 > 0).all()
lip = rows[selected & (rows.system == "NC-F")]


def stats(error):
    return [
        str(len(error)),
        f"{np.mean(error**2) ** 0.5:.2f}",
        f"{np.max(abs(error)):.2f}",
    ]


def table(filename, keys):
    cells = []
    for line in (root / filename).read_text().splitlines():
        parts = [v.strip().strip("$") for v in line.split(r"\\")[0].split("&")]
        if parts[0] in keys:
            cells.append(parts)
    return sorted(cells)


def ring_distance(raw):
    i = raw["stationary"]
    fixed = raw["rows"][i]
    assert np.max(np.abs(fixed["grad"])) < 6e-6
    for n, h in enumerate(raw["steps"]):
        grad = np.array([s["d"] for s in raw["rows"][i + 1 + 4 * n : i + 5 + 4 * n]])
        H = (grad[::2] - grad[1::2]) / (2 * h)
        assert np.linalg.eigvalsh((H + H.T) / 2).min() > 0
    return np.linalg.norm(fixed["v"]) * 0.529177210903


def deviations(ratio, dx=0):
    original = model.a
    try:
        model.a = ratio
        return np.array(
            [
                max(abs(model.liquidus(x + s * dx) - obs) for s in (-1, 1))
                for x, obs in zip(lip.x, lip.observed)
            ]
        )
    finally:
        model.a = original


with ZipFile(shell) as z:
    assert (
        z.read("molten-dft/results/parameters.csv")
        == (data / "ring_parameters.csv").read_bytes()
    )
    mobility = pd.read_csv(BytesIO(z.read("molten-shell/results/mobility.csv")))
    s8 = []
    for r in mobility.query("tag == 'nominal' and system != 'NC-F'").itertuples():
        w = r.d**2 / (1 + r.d**2)
        J = (1 - w) * r.elastic + w * r.mobile
        assert abs(J - r.variance_J) < 1.0e-8
        s8.append(
            [
                names[r.system],
                f"{r.d:.3f}",
                f"{w:.3f}",
                f"{r.elastic:.0f}",
                f"{r.mobile:.0f}",
                f"{J:.0f}",
            ]
        )
    assert len(s8) == 4 and sorted(s8) == table("dft_support.tex", names.values())
    s9 = []
    for r in (
        pd.read_csv(data / "ring_parameters.csv").query("system == 'NC-F'").itertuples()
    ):
        tag = f"{r.xc}_{r.basis}_{r.level}"
        na, cs = [
            ring_distance(json.loads(z.read(f"molten-dft/corrected/{salt}_{tag}.json")))
            for salt in ("NaF", "CsF")
        ]
        np.testing.assert_allclose([na, cs], [r.d_A, r.d_B], atol=1e-12, rtol=0)
        if tag == "pbe0_def2-svpd_2":
            assert abs(model.a - cs / na) < 1.0e-13
        s9.append(
            [
                r.xc.upper(),
                r.basis.replace("def2-", "").upper(),
                str(r.level),
                f"{na:.5f}",
                f"{cs:.5f}",
                *stats(deviations(cs / na))[1:],
            ]
        )
    actual = table("dft_support.tex", ["PBE0", "PBE"])
    for row in actual:
        row[1] = row[1].removeprefix("def2-")
    assert len(s9) == 6 and sorted(s9) == actual, s9

model.main()
seam = pd.read_csv(data / "liquidus.csv", index_col="id").SEAM.reindex(rows.index)
t5 = []
for key, name in [*names.items(), ("All", "All")]:
    mask = rows.system.eq(key) | (key == "All")
    error = rows.candidate - rows.observed
    t5.append(
        [
            name,
            *stats(error[mask & selected]),
            *stats((seam - rows.observed)[mask & selected])[1:],
        ]
    )
assert sorted(t5) == table("comparison.tex", [*names.values(), "All"]), t5
assert stats(error[alternate]) == ["104", "13.70", "47.32"]
assert stats(error[alternate & (rows.system == "NC-F")]) == ["35", "21.78", "47.32"]
for column, counts in {
    "SP": (40, 61),
    "FTsalt": (41, 63),
    "candidate": (56, 83),
}.items():
    ok = abs(rows[column] - rows.observed) < 10
    assert tuple(ok[m].sum() for m in (selected, full)) == counts
assert stats(deviations(2.9 / 2.3)) == ["12", "5.15", "8.30"]
assert [stats(deviations(model.a, dx))[2] for dx in (0.001, 0.002)] == [
    "10.27",
    "11.01",
]

# At fixed SP enthalpy, the activity ratio is independent of temperature.
for idx, dt, target in [("53", -10, "2.37"), ("S03", 10, "-5.65")]:
    x, T = rows.loc[idx, "x"], rows.loc[idx, "observed"] + dt
    fusion = 10847 + T * (156.584 + 0.00495 * T - 23.978 * log(T)) - 107000 / T
    excess = (1 - x) ** 2 * (955 + 5436 * x)
    required = -(fusion + excess) / (model.R * T) - log(x)
    assert f"{100 * expm1(required):.2f}" == target
    if idx == "53":
        f, d = model.excess(x, T)
        assert f"{100 * expm1(f + (1 - x) * d - excess / (model.R * T)):.2f}" == "4.51"
print(
    "Verified Tables 4, S8 and S9, projected ring minima, activity shifts and composition sensitivity."
)
