"""Reproduce historical experiments in a NEW directory without editing evidence."""

from pathlib import Path
import os
import sys
import shutil
import subprocess
import argparse
import hashlib

repo = Path(__file__).resolve().parents[1]
history = repo / "history"
math = Path("mathematical-thermodynamics")
cycles = Path("research-cycles")
front = cycles / "frontiers"
commands = {}


def add(name, path, *args):
    commands.setdefault(name, []).append((path, args))


def series(name, path, files):
    for f in files.split():
        add(name, path, sys.executable, f + ".py")


for s in sorted((history / math).glob("*/*.sh")):
    if s.name in {"reproduce.sh", "run.sh"}:
        add(s.parent.name, math / s.parent.name, "bash", s.name)
series(
    "thermal",
    math,
    "verify check_flinak flinak_bounds flinak_heat plot_heat thermal_pairs plot_pairs",
)
series(
    "ordering",
    math / "ordering",
    "joint_test checks plot matched cooperative discrimination coordination coordination_plot coordination_probe vibration activity_audit entropy_plot",
)
for test in sorted((history / math).glob("*/test*.py")):
    if "unittest" in test.read_text():
        add(
            "tests",
            test.parent.relative_to(history),
            sys.executable,
            "-m",
            "unittest",
            test.name,
        )
series("planning", Path("research-plan"), "review_checks shell_screen geometry_control")
series("planning", cycles / "next-models", "check")
for line in (history / cycles / "cycle1/REPRODUCE.md").read_text().splitlines():
    if line.startswith("python ") and line.endswith(".py"):
        add("cycle1", cycles / "cycle1", sys.executable, line.split()[1])
for name in ["cycle2", "cycle3", "validation", "collective", "feasibility"]:
    add(name, cycles / name, "bash", "replay.sh")
for label, code in [("4-6", "46"), ("7-9", "79"), ("10-12", "1012")]:
    add("cycles" + label, cycles, "bash", "replay" + code + ".sh")
for name in (
    "theory",
    "physics",
    "transfer",
    "binary",
    "solids",
    "forecast",
    "extra",
    "final",
    "plots",
    "check",
    "all",
):
    add("frontiers-" + name, front, "bash", "replay.sh", name)
for n, file in [(1, "check40"), (2, "check41"), (3, "checks42"), (12, "verify")]:
    series("audit", cycles / f"cycle{n}", file)
series("audit", math / "exchange38", "verify")
series("audit", math / "solids39", "verify39")
add("audit", front, "bash", "replay.sh", "check")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("task", choices=sorted(commands))
    ap.add_argument("directory", type=Path)
    arg = ap.parse_args()
    out = arg.directory.resolve()
    if repo in out.parents or out == repo or out.exists() or not __debug__:
        ap.error("use a new directory outside the repository and unoptimized Python")
    fresh = arg.task == "frontiers-all"

    def skip(folder, names):
        return ["results"] if fresh and Path(folder) == history / front else []

    shutil.copytree(history, out, ignore=skip)
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MPLCONFIGDIR=str(out / ".mpl"),
        PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
    )
    env.pop("PYTHONOPTIMIZE", None)
    for path, cmd in commands[arg.task]:
        print(path, *cmd, flush=True)
        subprocess.run(cmd, cwd=out / path, env=env, check=True)
    if fresh:

        def hashes(root):
            d = root / front / "results"
            return {
                str(p.relative_to(d)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in d.rglob("*")
                if p.is_file()
            }

        before, after = hashes(history), hashes(out)
        changed = sorted(
            p for p in before.keys() | after.keys() if before.get(p) != after.get(p)
        )
        if changed:
            raise SystemExit(
                "Review numerical or platform differences in " + str(changed)
            )
        print(len(after), "files match exactly")


if __name__ == "__main__":
    main()
