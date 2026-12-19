"""Rebuild selected numerical records from the unmodified ACS archive, group 135."""

import hashlib
import io
from pathlib import Path
import sys
import zipfile
import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
SHA = "565b48bf8cbbd0404e47dc294f6d22568881c2cb0cf425cf1078ecc49b0b89e5"


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected ACS file 59183478")
    with zipfile.ZipFile(path) as archive:
        data = archive.read("melting point/Melting point (data) - 135.xlsx")
    w, f = [
        openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=b)
        for b in (True, False)
    ]
    cp, ramps = [], []
    summary = list(w["Summary"].values)
    for name, start, flow, col, n in [("FLiNaK", 3, 1, 8, 4), ("NaCl-KCl", 7, 2, 0, 3)]:
        rows = list(list(w)[flow].values)[5:]
        seen = {}
        for i in range(6):
            v = summary[start - 1 + i // 2]
            onset, end = v[7 + i % 2], v[11 + i % 2]
            trace = tuple(
                r[2 * i : 2 * i + 2] for r in rows if None not in r[2 * i : 2 * i + 2]
            )
            peak = min(
                (pt for pt in trace if onset - 25 <= pt[0] <= end + 25),
                key=lambda pt: pt[1],
            )[0]
            ramps.append(
                dict(
                    salt=name,
                    scan=i + 1,
                    sample=i // 2 + 1,
                    ramp=i % 2 + 1,
                    onset_C=onset,
                    end_C=end,
                    span_K=end - onset,
                    min_voltage_C=peak,
                    same_trace_as=seen.get(trace, ""),
                )
            )
            seen[trace] = i + 1
        for k, (r, form) in enumerate(
            zip(w["Heat Capacity"].values, f["Heat Capacity"].values), 1
        ):
            if k < 4 or r[col] is None:
                continue
            y = r[col + 1 : col + n + 1]
            mean, sd = r[col + n + 1 : col + n + 3]
            if n == 4:
                assert form[13] == f"=AVERAGE(J{k}:M{k})"
                assert form[14] == f"=_xlfn.STDEV.P(J{k}:L{k})"
            np.testing.assert_allclose(
                [mean, sd], [np.mean(y), np.std(y[:3])], atol=1e-10
            )
            cp.append(
                dict(
                    salt=name,
                    row=k,
                    T_C=r[col],
                    mean=mean,
                    sd_sheet=sd,
                    sd_population=np.std(y),
                    sd_sample=np.std(y, ddof=1),
                    **{f"run{j + 1}": z for j, z in enumerate(y)},
                )
            )
    assert len(cp) == 136 and len(ramps) == 12
    for name, records in [("cp135", cp), ("scans135", ramps)]:
        pd.DataFrame(records).to_csv(
            HERE / "inputs" / f"{name}.csv", index=False, float_format="%.12g"
        )


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
