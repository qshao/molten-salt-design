"""Trace selected measurements to the original CC BY 4.0 Sekiguchi archive.

Default uses the bundled reduced tables. Optional argument /path/to/full.zip
checks SHA256 and regenerates only the five selected runs and log summaries.
See VAPOR.md for attribution, scope, alternate readings and limitations.
"""

import csv
from hashlib import sha256
import io
from pathlib import Path
import re
import sys
import zipfile
import numpy as np
from context41 import HERE41, OUT, read, save

BASE = HERE41 / "inputs"
RUNS = ("131225", "131226", "141203", "141208", "141212")
SALT = {
    "Cs": ("D", "B20", "E22"),
    "I": ("E", "C20", "F22"),
    "Li": ("J", "I20", "L22"),
    "Na": ("K", "J20", "M22"),
    "K": ("P", "O20", "R22"),
    "F": ("Q", "P20", "S22"),
}
ARCH = "13235f967e3353d63bd0fc49da5b95fb2b8012b82b4230573660f53d1eef8aea"


def logs(z, run, hours):
    (fname,) = [
        s
        for s in z.namelist()
        if s.endswith("GBD") and s.split("/")[-1].startswith(run + "-")
    ]
    raw = z.read(fname)
    header = raw[:8192].decode("cp932", "replace")

    def field(name):
        return re.search(r"(?m)^ +" + name + r" += +(.+)", header)[1].strip()

    assert field("Type").startswith("BigEndian, Short")
    assert int(field("HeaderSiz")) == 8192 and field("Sample") == "10s"
    fields = [k.strip() for k in field("Order").split(",")]
    dat = np.frombuffer(raw[8192:], ">i2").reshape(int(field("Counts")), len(fields))
    # Temperatures interpreted in 0.1 C units from room and plateau readings.
    # Exclude ramp, cool-down and any trailing unattended logging.
    mid = dat[360 : int(hours * 360)] / 10
    for j, channel in enumerate(fields):
        if not channel.startswith("CH"):
            continue
        assert "TC_K" in field(channel)
        yield dict(
            sheet=run,
            file=Path(fname).name,
            sha256=sha256(raw).hexdigest(),
            start=field("Start"),
            stop=field("Stop"),
            rows=len(dat),
            window_lo=360,
            window_hi=int(hours * 360),
            channel=channel,
            mean_C=mid[:, j].mean(),
            median_C=np.median(mid[:, j]),
            minimum_C=mid[:, j].min(),
            maximum_C=mid[:, j].max(),
            max_full_C=dat[:, j].max() / 10,
        )


def extract(src):
    import openpyxl

    assert sha256(src.read_bytes()).hexdigest() == ARCH
    raw = []
    trace = []
    assay = []
    with zipfile.ZipFile(src) as z:
        data = z.read("produced files/蒸気圧測定実験メモ.xlsx")
        assert (
            sha256(data).hexdigest()
            == "3235003efe39d203a1abfab6b29b98c3ea6ca6c995cc28891ee007960312204d"
        )
        w = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
        for run in RUNS:
            cells = {
                c.coordinate: c.value
                for row in w[run].rows
                for c in row
                if c.value is not None
            }

            def get(c):
                return cells.get(c, "")

            assert get("B6").strftime("%y%m%d") == run
            added = run[:2] == "13"
            if added:
                copy = w[run + "ver2"]
                assert all(copy[k].value == get(k) for k in ("E22", "F22", "E6", "F6"))
                assert copy["R22"].value == get("E32")
            trace.extend(logs(z, run, get("F6")))
            for el in ("Cs", "K", "I") if added else ("Li", "Na", "K", "F"):
                col, mass, pressure = SALT[el]
                small = added and el == "K"
                if small:
                    col, mass, pressure = "D", "B30", "E32"
                for i in [24, 26] if small else range(8, 18, 2):
                    raw.append(
                        dict(
                            sheet=run,
                            label_B4=get("B4"),
                            target_K=get("F4"),
                            measured_C=get("G4"),
                            flow=get("E6"),
                            hours=get("F6"),
                            element=el,
                            cell=col + str(i + 1),
                            vessel_g=get("C" + str(i)),
                            recovered_g=get("C" + str(i + 1)),
                            dilution=get(col + str(i)),
                            ppm=get(col + str(i + 1)),
                            molar_mass=get(mass),
                            readout=pressure,
                            pressure_Pa=get(pressure),
                            ref_Pa=get("B22"),
                        )
                    )
        for file, lines, j in [
            ("140108Cs", [34, 50, 134, 138], 7),
            ("141225CsK", [132, 136, 326, 346, 350, 354, 378, 382], 6),
            ("141217sekiguchiLiNa", [58, 63], 6),
        ]:
            data = z.read("raw files/" + file + ".csv").decode("cp932").splitlines()
            for i in lines:
                v = next(csv.reader([data[i - 1]]))
                assay.append(
                    dict(
                        file=file + ".csv",
                        line=i,
                        sample=v[1],
                        column=j + 1,
                        value=v[j].strip(),
                        other_column=j + 2
                        if file == "140108Cs"
                        else 11
                        if file.startswith("141217")
                        else "",
                        other_value=v[j + 1]
                        if file == "140108Cs"
                        else v[10].strip()
                        if file.startswith("141217")
                        else "",
                        note=v[-1] if file == "140108Cs" else "",
                    )
                )
    save(BASE / "memo.csv", raw)
    save(BASE / "logs.csv", trace)
    save(BASE / "assays.csv", assay)


def compute():
    rows = read(BASE / "memo.csv")
    trace = read(BASE / "logs.csv")
    outputs = []
    for run in RUNS:
        subset = [r for r in rows if r["sheet"] == run]
        data = subset[0]
        ar = float(data["flow"]) * 60 * float(data["hours"]) / 22400
        d = {}
        for el in dict.fromkeys(r["element"] for r in subset):
            s = [r for r in subset if r["element"] == el]
            # Empty cells contribute zero in the spreadsheet.
            mol = sum(
                (float(r["recovered_g"] or 0) - float(r["vessel_g"] or 0))
                * max(float(r["ppm"] or 0), 0)
                * float(r["dilution"] or 0)
                / 1e6
                for r in s
            ) / float(s[0]["molar_mass"])
            p = float(data["ref_Pa"]) * mol / (ar + mol)
            assert abs(p - float(s[0]["pressure_Pa"])) < 1.0e-10
            d[el] = p
        log = [r for r in trace if r["sheet"] == run]
        out = dict(
            sheet=run,
            target_K=data["target_K"],
            measured_K=273.15 + float(data["measured_C"]),
            flow=data["flow"],
            hours=data["hours"],
            nAr=ar,
            ch1_K=float(log[0]["median_C"]) + 273.15,
            ch2_K=float(log[1]["median_C"]) + 273.15,
            **{k: d.get(k, "") for k in SALT},
            Cs_over_K=d["Cs"] / d["K"] if "Cs" in d else "",
            balance_F_over_metals=d["F"] / (d["Li"] + d["Na"] + d["K"])
            if "F" in d
            else "",
        )
        outputs.append(out)
    save(OUT / "memo_replay.csv", outputs)
    return outputs


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(Path(sys.argv[1]))
    for row in compute():
        print(*[round(q, 5) if isinstance(q, float) else q for q in row.values()])
