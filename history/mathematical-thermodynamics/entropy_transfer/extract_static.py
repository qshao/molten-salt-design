"""Optional verification using Materials Project 2018/25 and JARVIS 3D archives."""

import gzip
from pathlib import Path
import hashlib
import csv
import json
import sys
import io
from base28 import read, save, IN

SHA = {
    "mpnostruct.gz": "48481abc390e0772defbbfa68d7db3b9bdef2519d407b82a581f2298f7df080f",
    "mp25.csv.gz": "f1d083a56cacb02cdcb556830f58216890f84503c6a19e1c53bf92939aaedb8e",
    "jarvis.gz": "3d0fc1315b74cf84071f16aa25bb93434dafbc83867beb75872064ac245bd747",
}


def recover(root):
    import ijson

    for name, digest in SHA.items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
    mp = {"mp-" + a["id"]: a["formula"] for a in read("phonon_archives", IN)}
    rows = []
    with gzip.open(root / "mp25.csv.gz", "rt") as f:
        for a in csv.DictReader(f):
            k = a["material_id"]
            if k in mp:
                assert a["formula"] == mp[k] and a["energy_type"] == "GGA"
                rows.append(
                    [
                        "MP25",
                        k,
                        k,
                        mp[k],
                        a["formation_energy_per_atom"],
                        a["energy_per_atom"],
                        a["spacegroup_symbol"],
                    ]
                )
    with gzip.open(root / "mpnostruct.gz") as f:
        for a in json.load(f)["data"]:
            if a[0] in mp:
                assert a[1] == mp[a[0]]
                rows.append(["MP18", a[0], a[0], a[1], a[-1], "", ""])
    with gzip.open(root / "jarvis.gz") as f:
        s = (
            f.read()
            .replace(b"NaN", b"null")
            .replace(b"-Infinity", b"null")
            .replace(b"Infinity", b"null")
        )
        for r in ijson.items(io.BytesIO(s), "data.item", use_float=True):
            k = r[13]
            if k in mp:
                rows.append(["JARVIS", k, r[7], mp[k], r[4], "", ""])
    save(
        "static",
        "source mpid id formula formation_eV_atom energy_eV_atom sg",
        sorted(rows),
        IN,
    )


if __name__ == "__main__":
    recover(Path(sys.argv[1]))
