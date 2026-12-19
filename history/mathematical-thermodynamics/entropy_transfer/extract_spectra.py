"""Optional PhononDB audit. No new forces, dynamics or electronic calculations.

Read only named entries after checking SHA256. See sources.md for versions.
"""

import hashlib
from pathlib import Path
import tarfile
import tempfile
from fractions import Fraction
import sys
import numpy as np
from base28 import IN, read, save, R

THETA = 6.62607015e-34 * 1e12 / 1.380649e-23


def unpack(root, meta):
    n = meta["id"]
    path = root / (n + ".tar.lzma")
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256"]:
        raise ValueError(n)
    folder = f"mp-{n}-20180417/"
    with tarfile.open(path) as f:
        return {
            k: f.extractfile(folder + k).read().decode()
            for k in [
                "phonon.yaml",
                "INCAR-relax",
                "INCAR-force",
                "phonopy.conf",
                "POSCAR-unitcell",
                "FORCE_SETS",
                "BORN",
                "PAW_dataset.txt",
            ]
            if folder + k in f.getnames()
        }


def record(base, meta):
    import yaml
    import phonopy

    data = unpack(base, meta)
    n = meta["id"]
    assert all("GGA = PS" in data[k] for k in ("INCAR-relax", "INCAR-force"))
    d = yaml.safe_load(data["phonon.yaml"])
    assert d["status"] == "done"
    cell = np.array(d["lattice"])
    lengths = np.linalg.norm(cell, axis=1)
    beta = np.degrees(np.arccos(cell[0] @ cell[2] / (lengths[0] * lengths[2])))
    N = len(d["points"])
    vol = np.linalg.det(cell)
    prim = [
        float(Fraction(k))
        for k in data["phonopy.conf"].split("PRIMITIVE_AXIS =")[1].split()
    ]
    prim = np.array(prim).reshape(3, 3)
    epsilon = z = ""
    if "BORN" in data:
        a = np.loadtxt(data["BORN"].splitlines()).reshape(3, 3, 3)
        e, b, c = a[:, 0, 0]
        np.testing.assert_allclose(
            a, np.einsum("i,jk->ijk", [e, b, c], np.eye(3)), atol=1e-6
        )
        assert abs(b + c) < 1e-6
        epsilon, z = e, abs(b)
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder)
        for k in ["POSCAR-unitcell", "FORCE_SETS", "BORN"]:
            if k in data:
                (p / k).write_text(data[k])
        for nac in [False, True] if "BORN" in data else [False]:
            ph = phonopy.load(
                unitcell_filename=p / "POSCAR-unitcell",
                supercell_matrix=d["supercell_matrix"],
                primitive_matrix=prim,
                is_nac=nac,
                force_sets_filename=p / "FORCE_SETS",
                born_filename=p / "BORN" if nac else None,
                fc_calculator="traditional",
                symmetrize_fc=True,
            )
            assert (ph.nac_params is not None) == nac
            np.testing.assert_allclose(ph.unitcell.cell, cell, atol=2e-6)
            assert len(ph.unitcell) == N
            if not nac:
                yield (
                    "crystals",
                    [
                        n,
                        meta["formula"],
                        ph.symmetry.dataset.international,
                        N,
                        len(ph.primitive),
                        d["electric_total_energy"],
                        vol,
                        *lengths,
                        beta,
                        epsilon,
                        z,
                    ],
                )
            for size in (8, 12, 16, 24):
                # even, shifted mesh avoids the three translational zero modes at Gamma
                ph.run_mesh([size] * 3, is_gamma_center=False, is_mesh_symmetry=False)
                nu = ph.mesh.frequencies
                wt = ph.mesh.weights
                q = ph.mesh.qpoints
                assert wt.sum() == size**3 and nu.shape == (
                    len(q),
                    3 * len(ph.primitive),
                )
                mult = np.broadcast_to(wt[:, None], nu.shape)
                Nmode = 6 * size**3 * len(ph.primitive) // 2
                assert mult.sum() == Nmode
                neg = mult[nu < 0].sum()
                loc = np.unravel_index(nu.argmin(), nu.shape)
                # 0.01 THz bins store total weight and frequency centroid, not a spectrum fit.
                code = np.floor(nu * 100).astype(int)
                start = code.min()
                counts = np.bincount((code - start).ravel(), weights=mult.ravel())
                sums = np.bincount((code - start).ravel(), weights=(mult * nu).ravel())
                ix = np.flatnonzero(counts)
                freq = sums[ix] / counts[ix]

                def free(f, w):
                    z = THETA * abs(f) / 750
                    return (
                        R
                        * 750
                        * np.sum((z / 2 + np.log(-np.expm1(-z))) * w)
                        * 6
                        / Nmode
                    )

                df = free(freq, counts[ix]) - free(nu, mult)
                yield (
                    "mesh",
                    [
                        n,
                        size,
                        int(nac),
                        Nmode,
                        int(neg),
                        round(nu.min(), 8),
                        round(nu.max(), 8),
                        *np.round(q[loc[0]], 8),
                        round(df, 6),
                    ],
                )
                if size in (12, 24):
                    for j, v in zip(ix, freq, strict=True):
                        yield "modes", [n, size, int(nac), int(counts[j]), round(v, 8)]


def main(root):
    rows = {"crystals": [], "mesh": [], "modes": []}
    for a in read("phonon_archives", IN):
        print(a["formula"], flush=True)
        for k, row in record(root, a):
            rows[k].append(row)
    for k, fields in [
        ("crystals", "id formula space atoms primitive E_eV volume a b c beta eps z"),
        ("mesh", "id mesh nac modes negative min_THz max_THz q1 q2 q3 delta_F750"),
        ("modes", "id mesh nac count nu_THz"),
    ]:
        save(k, fields, rows[k], IN)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
