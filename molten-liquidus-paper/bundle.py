"""Package the paper and verify the provenance of all supplied numerical inputs."""

from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256

root = Path(__file__).resolve().parent
names = [
    "*.py",
    "*.sh",
    "*.md",
    "*.tex",
    "*.pdf",
    "*.png",
    "requirements.txt",
    "calculator/*.py",
    "calculator/*.json",
    "calculator/*.csv",
    "calculator/*.md",
    "inputs/*.csv",
    "provenance/*.py",
    "provenance/*.csv",
    "results/*.csv",
]
files = {str(p.relative_to(root)): p for pattern in names for p in root.glob(pattern)}
unverified = {f.name for f in (root / "inputs").glob("*.csv")}
for key in ["activity", "comparison"]:
    name = f"molten-{key}.zip"
    path = root / "provenance" / name
    if not path.exists():
        path = root.parent / name
    files["provenance/" + name] = path
    with ZipFile(path) as old:
        for member in old.namelist():
            base = Path(member).name
            if (
                base in unverified
                and old.read(member) == (root / "inputs" / base).read_bytes()
            ):
                unverified.remove(base)
        if key == "activity":
            for p in (root / "calculator").glob("*"):
                if p.suffix in [".py", ".csv", ".json"]:
                    before = old.read("molten-variational/calculator/" + p.name)
                    current = p.read_bytes()
                    if p.name == "liquid.py":
                        # CLI selects a panel. All numerical functions must match.
                        assert b"def main():" in current and b"def main():" in before
                        before, current = [
                            b.split(b"def main():")[0] for b in (before, current)
                        ]
                    assert current == before, p.name
assert not unverified, unverified
manifest = []
with ZipFile(root.parent / (root.name + ".zip"), "w", ZIP_DEFLATED) as out:
    for name, path in sorted(files.items()):
        raw = path.read_bytes()
        manifest.append(sha256(raw).hexdigest() + "  " + name + "\n")
        out.writestr(root.name + "/" + name, raw)
    out.writestr(root.name + "/SHA256SUMS", "".join(manifest))
print("Verified source inputs and archived", len(files), "files.")
