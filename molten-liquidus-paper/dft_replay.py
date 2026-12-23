"""Reconstruct DFT-SEAM inputs from gradients, or rerun the electronic jobs."""

from argparse import ArgumentParser
import csv
from io import BytesIO, StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

import numpy as np
from calculator.historical import LIQUIDS, R

root = Path(__file__).resolve().parent
archive = root / "provenance/molten-cage.zip"
if not archive.exists():
    archive = root.parent / archive.name
systems = ["LK-Cl", "LK-F", "NC-Cl", "NR-F"]
bohr = 0.529177210903
hartree = 2625499.64
temperature_unit = (
    np.sqrt(4.3597447222071e-18 / (bohr * 1e-10) ** 2 / 1.66053906660e-27)
    * 1.054571817646e-34
    / 1.380649e-23
)
unit = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3.0)
shell = "molten-shell/"
ring = "molten-dft/"
sources = (
    [shell + f + ".py" for f in ("field", "geometry", "modes")]
    + [ring + "rings.py", "molten-asymmetry/inputs.csv"]
    + ["molten-cooperation/qc/relax/geom-F" + m + m + ".json" for m in ["Na", "Cs"]]
)


def prepare(z, folder):
    folder.mkdir(parents=True, exist_ok=False)
    for file in sources:
        dest = folder / file
        dest.parent.mkdir(exist_ok=True, parents=True)
        dest.write_bytes(z.read(file))
    script = folder / "calculate.py"
    script.write_text("""from pathlib import Path
import sys
base = Path(__file__).resolve().parent
sys.path[:0] = [str(base/'molten-shell'),str(base/'molten-dft')]
import rings, field, modes
settings=('pbe0','def2-svpd',2)
for salt in ('NaF','CsF'):
    rings.run((salt,*settings))
for k in ('LK-Cl','LK-F','NC-Cl','NR-F'):
    for j in range(5):
        mode='local' if j in (0,4) else 'species'
        if not field.worker((k,j,mode,*settings)):
            raise RuntimeError((k,j))
for case in modes.series('standard'):
    if case[0]!='CsF':
        modes.job(case)
""")
    compile(script.read_text(), str(script), "exec")
    print("Prepared source files and starting coordinates only in", folder)
    return script


def hessian(g, h):
    a = np.array(g)
    a = (a[::2] - a[1::2]) / (2 * h)
    return (a + a.T) / 2


def reduce_data(z, folder=None):
    def record(path):
        return json.loads(
            z.read(path) if folder is None else (folder / path).read_bytes()
        )

    radii = {
        r["salt"]: (float(r["dlo"]) + float(r["dhi"])) / (2 * bohr)
        for r in csv.DictReader(
            StringIO(z.read("molten-asymmetry/inputs.csv").decode())
        )
    }
    ref = {
        r["system"]: r
        for r in csv.DictReader(
            StringIO(z.read(shell + "results/mobility.csv").decode())
        )
        if r["tag"] == "nominal"
    }
    lengths = []
    for salt in ["NaF", "CsF"]:
        a = record(ring + "corrected/" + salt + "_pbe0_def2-svpd_2.json")
        rows = a["rows"]
        opt = rows[a["stationary"]]
        assert max(abs(np.array(opt["d"]))) <= 6e-6
        assert a["steps"] == [0.012, 0.006]
        for i, h in enumerate(a["steps"]):
            chunk = rows[-8 + i * 4 :][:4]
            np.testing.assert_allclose(
                np.array([r["v"] for r in chunk]) - opt["v"],
                h * np.array([[1, 0], [-1, 0], [0, 1], [0, -1]]),
                atol=1e-11,
            )
            assert np.linalg.eigvalsh(hessian([r["d"] for r in chunk], h)).min() > 0
        lengths.append(bohr * np.linalg.norm(opt["v"]))
    np.testing.assert_allclose(
        lengths, [2.0733543462, 2.6657883104], atol=2e-5 if folder else 1e-10, rtol=0
    )
    print(
        "Na-F %.10f A, Cs-F %.10f A, ratio %.8f" % (*lengths, lengths[1] / lengths[0])
    )
    for key in systems:
        salts = LIQUIDS[key]["salts"]
        te = LIQUIDS[key]["T_e"]
        mass = 35.45 if key.endswith("Cl") else 18.99840316
        M = []
        spring = {}
        for j in range(5):
            mode = "local" if j in (0, 4) else "species"
            a = record(shell + f"qc/field/{key}-{j}-{mode}-pbe0-def2-svpd-2.json")
            assert (
                a["case"] == [key, j, mode, "pbe0", "def2-svpd", 2]
                and a["step"] == 0.009
            )
            rows = a["rows"]
            opt = rows[a["opt"]]
            axis = np.array(a["axis"])
            displacements = (
                np.array([r["shift"] for r in rows[-6:]]) - axis * a["shift"]
            )
            np.testing.assert_allclose(
                displacements,
                0.009 * np.repeat(np.eye(3), 2, axis=0) * np.tile([1, -1], 3)[:, None],
                atol=1e-10,
            )
            H = hessian([r["grad"][-1] for r in rows[-6:]], a["step"])
            eig = np.linalg.eigvalsh(H)
            assert eig.min() > 0
            y = temperature_unit * np.sqrt(eig / mass) / (2 * te)
            M.append(
                (opt["energy"] - rows[0]["energy"]) * hartree
                + R * te * np.log(2 * np.sinh(y)).sum()
            )
            if j == 2:
                h = axis @ H @ axis
                u = temperature_unit * np.sqrt(h / mass) / (2 * te)
                d = abs(a["shift"]) / np.sqrt(R * te * u / (hartree * h * np.tanh(u)))
            if j in (0, 4):
                salt = salts[int(j == 0)]
                # NaF has the same pure environment in both sodium fluorides.
                parent = "NC-F" if salt == "NaF" else key
                m = record(
                    shell + f"qc/modes/{salt}-{parent}-{j}-pbe0-def2-svpd-2.json"
                )
                assert abs(m["rows"][0]["energy"] - rows[0]["energy"]) < 1e-8
                assert m["steps"] == [0.014, 0.007]
                partial = []
                for i, step in enumerate(m["steps"]):
                    group = m["rows"][1 + i * 4 : 5 + i * 4]
                    np.testing.assert_allclose(
                        [r["dr"] for r in group],
                        step
                        * np.array([[1, 0, 0, 0], [-1, 0, 0, 0], [1] * 4, [-1] * 4]),
                    )
                    grad = (np.array(group[0]["grad"]) - group[1]["grad"]) / (2 * step)
                    radial = (grad[:4] * unit).sum(axis=1)
                    partial.append(
                        np.array([radial[0] - radial[1:].mean(), -unit[0] @ grad[-1]])
                    )
                shear, coupling = (4 * partial[1] - partial[0]) / 3
                spring[salt] = shear - 4 * coupling**2 / np.trace(H)
                assert spring[salt] > 0
        ka, kb = [spring[s] for s in salts]
        delta = radii[salts[0]] - radii[salts[1]]
        n = np.arange(5)
        U = hartree * n * (4 - n) * ka * kb * delta**2 / (2 * (n * ka + (4 - n) * kb))
        w = d * d / (1 + d * d)
        elastic, mobile = np.array([U, M]) @ np.array([-1, 4, -6, 4, -1])
        J = (1 - w) * elastic + w * mobile
        values = [d, w, elastic, mobile, J]
        expected = [
            float(ref[key][k])
            for k in ["d", "variance", "elastic", "mobile", "variance_J"]
        ]
        np.testing.assert_allclose(
            values, expected, rtol=0, atol=2e-6 if folder is None else 0.1
        )
        if folder:
            np.testing.assert_allclose(values[:2], expected[:2], rtol=0, atol=1e-4)
        print("%s  d=%.6f  w=%.6f  DU=%.3f  DM=%.3f  J=%.3f J/mol" % (key, *values))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--prepare", type=Path, help="Write fresh inputs only")
    opts.add_argument(
        "--recompute",
        type=Path,
        help="Prepare a new directory, run PySCF and check results",
    )
    opts.add_argument("--read", type=Path, help="Check an existing recomputation")
    args = parser.parse_args()
    with ZipFile(archive) as cage, ZipFile(BytesIO(cage.read("molten-shell.zip"))) as z:
        if args.prepare or args.recompute:
            script = prepare(z, args.prepare or args.recompute)
            if args.recompute:
                subprocess.run(
                    [sys.executable, str(script)],
                    check=True,
                    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"),
                )
        if not args.prepare:
            reduce_data(z, args.recompute or args.read)
