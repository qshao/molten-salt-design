"""Build a self-contained snapshot from the frozen study and authored files."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile
from hashlib import sha256
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def pack(path):
    files = {}
    for line in (HERE / "frozen.sha256").read_text().splitlines():
        h, n = line.split("  ", 1)
        files[n] = (ROOT / n).read_bytes()
        assert sha256(files[n]).hexdigest() == h
    with ZipFile(ROOT / "mathematical-thermodynamics/solids39.zip") as data:
        for n in data.namelist():
            if n.endswith("/"):
                continue
            name = "mathematical-thermodynamics/" + n
            if n != "SHA256SUMS":
                assert data.read(n) == (ROOT / name).read_bytes()
            files[name] = data.read(n)
    legacy_plan = "mathematical-thermodynamics/overlap36/plan.md"
    files[legacy_plan] = (ROOT / legacy_plan).read_bytes()
    for base in [ROOT / "research-plan", HERE]:
        for f in base.rglob("*"):
            if (
                not f.is_file()
                or f.suffix
                not in [
                    ".py",
                    ".csv",
                    ".cpp",
                    ".md",
                    ".png",
                    ".pdf",
                    ".sha256",
                    ".json",
                    ".txt",
                    ".toml",
                    ".sh",
                ]
                or any(
                    v.startswith(".") or v == "__pycache__"
                    for v in f.relative_to(base).parts
                )
            ):
                continue
            files[f.relative_to(ROOT).as_posix()] = f.read_bytes()
    with ZipFile(path, "w", compression=ZIP_DEFLATED, compresslevel=6) as arc:
        for n in sorted(files):
            arc.writestr(n, files[n])
        arc.writestr(
            "MANIFEST.sha256",
            "".join(
                sha256(files[n]).hexdigest() + "  " + n + "\n" for n in sorted(files)
            ),
        )
    print(path, len(files), path.stat().st_size)


if __name__ == "__main__":
    pack(Path(sys.argv[1]))
