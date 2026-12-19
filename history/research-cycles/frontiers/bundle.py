"""Pack from the research workspace using the historical archive rules."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
import tempfile, sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from pack import pack


def build(dest):
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "original.zip"
        pack(base)
        with ZipFile(base) as f:
            files = {n: f.read(n) for n in f.namelist() if n != "MANIFEST.sha256"}
        history = ROOT / "mathematical-thermodynamics" / "hierarchical_response"
        for p in [
            *HERE.rglob("*.csv.gz"),
            *HERE.glob("*.tex"),
            history / "README.md",
            history / "report.pdf",
        ]:
            files[p.relative_to(ROOT).as_posix()] = p.read_bytes()
        with ZipFile(dest, "w", compression=ZIP_DEFLATED, compresslevel=6) as arc:
            for n in sorted(files):
                arc.writestr(n, files[n])
            arc.writestr(
                "MANIFEST.sha256",
                "".join(
                    sha256(files[n]).hexdigest() + "  " + n + "\n"
                    for n in sorted(files)
                ),
            )
        print(dest, len(files), dest.stat().st_size)


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "Frontiers.zip")
