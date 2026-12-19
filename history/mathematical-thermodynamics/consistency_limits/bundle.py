"""Deterministic supplement including the inherited inputs and readers."""

from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

STUDY = Path(__file__).resolve().parent
ROOT = STUDY.parent


def files():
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
        yield from STUDY.glob(pattern)
    for folder, names in {
        "coordination_response": "certificate.md sources.md README.md report.pdf activity.py anchored_bound.py certify.py environment.py envelope.py evaluate.py field_bound.py heavy_transfer.py historical.py intervals.py model.py phase.py population.py probe.py response.py scenario.py scores.py tail.py",
        "coordination_response/results": "predictions.csv grid_balance.csv saturation.csv",
        "framework": "sharing.py liquid.py references.py reduction.pdf README.md",
        "microscopic": "sources.md README.md report.pdf flinak.py predict.py",
        "microscopic/results": "stress.csv rotor_points.csv sodium_residuals.csv holm_points.csv database_comparison.csv heavy_markers.csv alkali_targets.csv",
        "microscopic/inputs": "intervals.csv alkali.csv heavy_phase.csv holm.csv",
        "ordering": "observations.py sources.md",
        "consistency": "README.md report.pdf",
        "connectivity": "connectivity.pdf",
    }.items():
        yield from (ROOT / folder / name for name in names.split())
    yield from (ROOT / "coordination_response" / "inputs").glob("*.csv")


def build():
    contents = {
        "README.md": b"""# Testing a common molten-fluoride Gibbs energy

Read [the report](consistency_limits/report.pdf) and [the guide](consistency_limits/README.md).
Use 'sha256sum --check --quiet SHA256SUMS' from this directory before rebuilding.
Run 'bash consistency_limits/reproduce.sh' from here.

The other folders contain selected files from earlier work for inputs and context.
This archive reproduces the consistency_limits study. Earlier reports may link to
additional materials outside this package.
"""
    }
    contents.update(
        {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in sorted(files())}
    )
    contents["SHA256SUMS"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k, v in contents.items()
    ).encode()
    output = ROOT / "consistency_limits_study.zip"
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
