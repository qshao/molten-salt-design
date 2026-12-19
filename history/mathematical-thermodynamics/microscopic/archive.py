"""Package the self-contained study directory and its inherited source modules."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED

study = Path(__file__).resolve().parent
root = study.parent
files = [root / f for f in ["thermal_pairs.py", "flinak_bounds.py", "flinak_heat.py"]]
files += [
    root / "ordering" / f
    for f in (
        "joint_test.py",
        "observations.py",
        "matched.py",
        "coordination.py",
        "cooperative.py",
        "vibration.py",
        "matched_hot.csv",
        "sources.md",
    )
]
for pattern in [
    "*.py",
    "*.md",
    "*.tex",
    "*.pdf",
    "*.sh",
    "requirements.txt",
    "inputs/*.csv",
    "results/*.csv",
    "plots/*.pdf",
]:
    files.extend(study.glob(pattern))

archive = root / "microscopic_study.zip"
with ZipFile(archive, "w", compression=ZIP_DEFLATED, compresslevel=8) as z:
    z.writestr(
        "README.md",
        "# Molten alkali fluorides\n\nStart with [the report](microscopic/report.pdf) and [the replication guide](microscopic/README.md). Run `bash microscopic/run.sh` from this directory.\n",
    )
    lines = []
    for f in sorted(files):
        name = f.relative_to(root).as_posix()
        data = f.read_bytes()
        z.writestr(name, data)
        lines.append(sha256(data).hexdigest() + "  " + name)
    z.writestr("SHA256SUMS", "\n".join(lines) + "\n")
with ZipFile(archive) as z:
    assert z.testzip() is None
    print(archive.name, len(z.namelist()), archive.stat().st_size)
