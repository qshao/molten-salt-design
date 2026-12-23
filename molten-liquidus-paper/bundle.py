"""Package the paper and verify the provenance of all supplied numerical inputs."""

import csv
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
    "literature/*.py",
    "literature/*.csv",
    "literature/*.md",
    "literature/*.sha256",
]
files = {str(p.relative_to(root)): p for pattern in names for p in root.glob(pattern)}
for name, fallback in [
    ("provenance/molten-cage.zip", root.parent / "molten-cage.zip"),
    ("provenance/compare.py", root.parent / "molten-errors" / "compare.py"),
]:
    local = root / name
    files[name] = local if local.is_file() else fallback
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
                    if p.name == "samuseva.csv":
                        with (
                            (root / "inputs/predictions.csv").open() as raw,
                            p.open() as out_csv,
                        ):
                            reader = csv.DictReader(out_csv)
                            expected = [
                                {k: r[k] for k in reader.fieldnames}
                                for r in csv.DictReader(raw)
                                if r["name"] == "SP" and r["source"] == "Samuseva"
                            ]
                            assert len(expected) == 13 and expected == list(reader)
                        continue
                    if p.name == "liquid.py":
                        # The new model is checked independently by seam_check and check.
                        continue
                    orig = "liquid.py" if p.name == "historical.py" else p.name
                    before = old.read("molten-variational/calculator/" + orig)
                    current = p.read_bytes()
                    if p.name == "historical.py":
                        # CLI selects a panel. All numerical functions must match.
                        assert b"def main():" in before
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
