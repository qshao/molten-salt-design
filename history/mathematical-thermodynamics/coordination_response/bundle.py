"""Build and check a self-contained archive for the coordination study."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parent


def build():
    files = []
    for pattern in (
        "*.py",
        "*.sh",
        "*.tex",
        "*.pdf",
        "*.md",
        "requirements.txt",
        "inputs/*.csv",
        "results/*.pdf",
        "results/*.csv",
    ):
        files.extend(STUDY.glob(pattern))
    for folder, names in {
        "framework": "sharing.py liquid.py references.py reduction.pdf",
        "microscopic": "sources.md README.md report.pdf flinak.py predict.py",
        "microscopic/results": "stress.csv rotor_points.csv sodium_residuals.csv holm_points.csv database_comparison.csv heavy_markers.csv alkali_targets.csv",
        "microscopic/inputs": "intervals.csv alkali.csv heavy_phase.csv holm.csv",
        "ordering": "observations.py sources.md",
        "consistency": "README.md report.pdf",
        "connectivity": "connectivity.pdf",
    }.items():
        files.extend(ROOT / folder / name for name in names.split())
    contents = {
        "README.md": b"""# Coordination and robustness in molten alkali fluorides

Read the [study](coordination_response/report.pdf) and [guide](coordination_response/README.md).
Check the unpacked files with `sha256sum --check --quiet SHA256SUMS`.
Run `bash coordination_response/reproduce.sh` from here.
The neighboring directories contain selected background files and the inputs needed by this study.
They are excerpts from earlier work. Only the coordination_response study is packaged for reproduction.
"""
    }
    contents.update(
        {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in sorted(files)}
    )
    contents["SHA256SUMS"] = "".join(
        f"{sha256(b).hexdigest()}  {k}\n" for k, b in contents.items()
    ).encode()
    output = ROOT / "coordination_response_study.zip"
    with ZipFile(output, "w") as z:
        for k, v in contents.items():
            z.writestr(
                ZipInfo(k, date_time=(2026, 12, 16, 16, 3, 36)),
                v,
                compress_type=ZIP_DEFLATED,
                compresslevel=8,
            )
    with ZipFile(output) as z:
        assert z.testzip() is None
        print(output, len(z.namelist()), output.stat().st_size)


if __name__ == "__main__":
    build()
