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
    import runpy

    prior = runpy.run_path(str(ROOT / "entropy_transfer" / "bundle.py"))
    yield from prior["files"]()


def build():
    contents = {
        "README.md": b"""# Statistical Gibbs networks for molten fluorides

Read [the report](statistical_network/report.pdf) and [the guide](statistical_network/README.md).
Use 'sha256sum --check --quiet SHA256SUMS' from this directory before rebuilding.
Run 'bash statistical_network/reproduce.sh' from here.

The other folders contain selected files from earlier work for inputs and context.
This archive reproduces the statistical_network study. Earlier reports may link to
additional materials outside this package.
"""
    }
    contents.update(
        {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in sorted(files())}
    )
    contents["SHA256SUMS"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k, v in contents.items()
    ).encode()
    output = ROOT / "statistical_network_study.zip"
    with ZipFile(output, "w") as z:
        for k, v in contents.items():
            z.writestr(
                ZipInfo(k, date_time=(2026, 12, 16, 18, 6, 28)),
                v,
                compress_type=ZIP_DEFLATED,
                compresslevel=8,
            )
    with ZipFile(output) as z:
        assert z.testzip() is None
        print(output, len(z.namelist()), output.stat().st_size)


if __name__ == "__main__":
    build()
