"""Build a self-contained Study 39 bundle including frozen prior inputs."""

import zipfile
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "overlap36"
PRIOR = HERE.parent / "liquidus37"
paths = [p for pat in ("*.py", "*.sh", "*.md", "results/*.csv") for p in HERE.glob(pat)]
paths += [HERE / "freezing.pdf", HERE / "freezing.png"]
paths += [
    HERE.parent / "exchange38" / p
    for p in [
        "core.py",
        "route.py",
        "results/predictions.csv",
        "solid_bound.md",
        "convex.py",
        "feasibility.py",
        "results/solid_limits.csv",
        "results/convex_exclusion.csv",
        "results/convex_polynomial.csv",
    ]
]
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
    HERE.parent / "solids39.zip", "w", compression=zipfile.ZIP_DEFLATED
) as z:
    sums = []
    for p in sorted(paths):
        key = str(p.relative_to(HERE.parent))
        z.write(p, key)
        sums.append(sha256(p.read_bytes()).hexdigest() + "  " + key)
    z.writestr("SHA256SUMS", "\n".join(sums) + "\n")
