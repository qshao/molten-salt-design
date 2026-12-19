"""Build a self-contained Study 38 bundle including frozen prior inputs."""

import zipfile
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "overlap36"
PRIOR = HERE.parent / "liquidus37"
paths = [p for pat in ("*.py", "*.sh", "*.md", "results/*.csv") for p in HERE.glob(pat)]
paths += [HERE / "study38.pdf", HERE / "compare.png"]
paths += [PRIOR / p for p in ["study37.py", "results/points.csv", "results/ledger.csv"]]
paths += list(BASE.glob("*.py")) + list(BASE.glob("inputs/*.csv"))
paths += [BASE / p for p in ["theory.md", "sources.md", "requirements.txt"]]
paths += [
    BASE / "results" / (p + ".csv")
    for p in [
        "compatible_scores",
        "pressure",
        "sensitivity_design",
        "readout_points",
        "final_points",
        "grades_groups",
    ]
]
with zipfile.ZipFile(
    HERE.parent / "exchange38.zip", "w", compression=zipfile.ZIP_DEFLATED
) as z:
    sums = []
    for p in sorted(paths):
        key = str(p.relative_to(HERE.parent))
        z.write(p, key)
        sums.append(sha256(p.read_bytes()).hexdigest() + "  " + key)
    z.writestr("SHA256SUMS", "\n".join(sums) + "\n")
