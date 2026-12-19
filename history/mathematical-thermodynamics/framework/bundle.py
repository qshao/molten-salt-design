"""Build a portable copy of the derivation with the source inputs used by the tests."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED

study = Path(__file__).resolve().parent
root = study.parent
prior = root / "microscopic"
files = [
    prior / name
    for name in (
        "predict.py",
        "flinak.py",
        "report.pdf",
        "sources.md",
        "results/database_comparison.csv",
        "results/rotor_points.csv",
        "results/stress.csv",
    )
]
files.extend((prior / "inputs").glob("*.csv"))
files.append(root / "ordering/sources.md")
for pattern in (
    "*.py",
    "*.sh",
    "*.md",
    "*.tex",
    "*.pdf",
    "*.csv",
    "results/*.csv",
    "results/*.pdf",
):
    files.extend(study.glob(pattern))
archive = root / "framework_study.zip"
with ZipFile(archive, "w", compression=ZIP_DEFLATED, compresslevel=8) as z:
    contents = {
        "README.md": b"# Microscopic derivation for molten fluorides\n\nRead [the report](framework/reduction.pdf) or [the guide](framework/README.md). Verify with `sha256sum -c SHA256SUMS` then run `bash framework/reproduce.sh`.\n"
    }
    contents.update({p.relative_to(root).as_posix(): p.read_bytes() for p in sorted(files)})
    for path, body in contents.items():
        z.writestr(path, body)
    z.writestr(
        "SHA256SUMS",
        "".join(f"{sha256(body).hexdigest()}  {path}\n" for path, body in contents.items()),
    )
with ZipFile(archive) as z:
    assert z.testzip() is None
    print(archive.name, len(z.namelist()), archive.stat().st_size)
