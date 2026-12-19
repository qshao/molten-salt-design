"""Deterministic supplement including the inherited inputs and readers."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parent


def files():
    for pattern in (
        "*.py",
        "*.cpp",
        "*.sh",
        "*.tex",
        "*.html",
        "*.pdf",
        "*.md",
        "requirements.txt",
        "inputs/*.csv",
        "results/*.pdf",
        "results/*.csv",
    ):
        yield from STUDY.glob(pattern)


def build():
    contents = {
        "README.md": b"""# Thermodynamic limits in molten halides

Read [the guide](overlap36/README.md).
Use 'sha256sum --check --quiet SHA256SUMS' from this directory before rebuilding.
Run 'bash overlap36/reproduce.sh' from here.

"""
    }
    contents.update(
        {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in sorted(files())}
    )
    contents["SHA256SUMS"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k, v in contents.items()
    ).encode()
    output = ROOT / "overlap36_study.zip"
    with ZipFile(output, "w") as z:
        for k, v in contents.items():
            z.writestr(
                ZipInfo(k, date_time=(2026, 12, 17, 17, 29, 24)),
                v,
                compress_type=ZIP_DEFLATED,
                compresslevel=8,
            )
    with ZipFile(output) as z:
        assert z.testzip() is None
        print(output, len(z.namelist()), output.stat().st_size)


if __name__ == "__main__":
    build()
