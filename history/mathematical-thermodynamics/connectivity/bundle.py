"""Package only the files needed to read and rerun this supplement."""

from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

study = Path(__file__).resolve().parent
root = study.parent
files = [
    root / "framework" / p for p in ("sharing.py", "liquid.py", "references.py", "reduction.pdf")
]
files += [
    root / "microscopic" / p
    for p in (
        "sources.md",
        "predict.py",
        "flinak.py",
        "results/stress.csv",
        "results/graphs.csv",
        "results/rotor_points.csv",
    )
]
files.extend((root / "microscopic/inputs").glob("*.csv"))
files.append(root / "ordering/sources.md")
for pattern in ("*.py", "*.tex", "*.pdf", "*.sh", "*.md", "results/*.pdf", "results/*.csv"):
    files.extend(study.glob(pattern))
out = root / "connectivity_study.zip"
contents = {
    "README.md": b"# Ionic connectivity\n\n[Report](connectivity/connectivity.pdf) and [reproduction guide](connectivity/README.md). Verify with `sha256sum --check --quiet SHA256SUMS` and run `bash connectivity/reproduce.sh`.\n"
}
contents.update({p.relative_to(root).as_posix(): p.read_bytes() for p in sorted(files)})
with ZipFile(out, "w", compression=ZIP_DEFLATED, compresslevel=8) as arc:
    for p, b in contents.items():
        arc.writestr(p, b)
    arc.writestr(
        "SHA256SUMS", "".join(f"{sha256(b).hexdigest()}  {p}\n" for p, b in contents.items())
    )
with ZipFile(out) as arc:
    assert arc.testzip() is None
    print(out.name, len(arc.namelist()), out.stat().st_size)
