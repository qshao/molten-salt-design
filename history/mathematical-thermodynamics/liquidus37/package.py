"""Bundle the study and the frozen subset of Study 36 used by the scripts."""

import zipfile
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "overlap36"
paths = (
    list(HERE.glob("*.py"))
    + list(HERE.glob("*.md"))
    + list(HERE.glob("*.sh"))
    + list((HERE / "results").glob("*.csv"))
    + [HERE / "liquidus.pdf", HERE / "liquidus.png"]
)
paths += list(BASE.glob("*.py")) + list((BASE / "inputs").glob("*.csv"))
paths += [BASE / p for p in ("sources.md", "theory.md", "requirements.txt")]
paths += [
    BASE / "results" / (p + ".csv")
    for p in ("final_points", "readout_points", "grades_groups", "compatible_scores")
]
with zipfile.ZipFile(
    HERE.parent / "liquidus37.zip", "w", compression=zipfile.ZIP_DEFLATED
) as z:
    hashes = []
    for path in sorted(paths):
        key = str(path.relative_to(HERE.parent))
        z.write(path, key)
        hashes.append(sha256(path.read_bytes()).hexdigest() + "  " + key)
    z.writestr("SHA256SUMS", "\n".join(hashes) + "\n")
