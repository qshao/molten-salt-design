"""Fast regression checks for the first research cycle and frozen inputs."""

from hashlib import sha256
from collections import Counter
from context40 import ROOT, HERE, OUT, read
from provenance import ledger, compare
from verify_branch import verify
from verify_thermal import check


def coverage():
    # Every successful terminal box is accounted for, with no missing T bands.
    for version in ("published", "extrapolate", "alternative"):
        rows = read(OUT / f"directed_{version}.csv")
        assert sum(int(q["point_checks"]) for q in rows) == 1140
        assert all(q["success"] == "1" for q in rows)
        for a in ("F", "Cl"):
            assert (
                sum(int(q["high"]) - int(q["low"]) for q in rows if q["halide"] == a)
                == 1050
            )
        if version == "alternative":
            continue
        good = [
            q
            for f in ["stress_curvature", "refine"]
            for q in read(OUT / f"{f}.csv")
            if q["version"] == version
            and q["ideal_fraction"] == "0.2"
            and q["success"] == "1"
        ]
        for a in ("F", "Cl"):
            bands = sorted(
                (int(q["low"]), int(q["high"])) for q in good if q["halide"] == a
            )
            assert (
                bands[0][0] == 450
                and bands[-1][1] == 1500
                and all(m[1] == n[0] for m, n in zip(bands, bands[1:]))
            )
        for q in good:
            assert int(q["boxes"]) == 2 * (int(q["passed"]) + int(q["skipped"])) - 1
        print(
            version,
            "0.2 lower bound",
            len(good),
            "bands",
            sum(int(r["boxes"]) for r in good),
            "visits",
        )


def main():
    for line in (HERE.parent / "frozen.sha256").read_text().splitlines():
        h, p = line.split("  ", 1)
        assert sha256((ROOT / p).read_bytes()).hexdigest() == h
    coverage()
    verify()
    check()
    check("thermal6")
    tab = ledger()
    assert sum(q["table"] for q in tab) == 24
    assert Counter(q["event_class"] for q in tab)["plot_ternary"] == 70
    full = next(
        q for q in compare(tab) if q["panel"] == "full" and q["model"] == "study38"
    )
    assert (
        abs(full["rms_K"] - 15.161638978363445) < 1e-10
        and full["below10"] == 245
        and full["peak_id"] == 751
    )
    rows = read(OUT / "numerical.csv")
    for model in ("study38", "SP"):
        pts = [q for q in rows if q["model"] == model]
        assert len(pts) == 29 and sum(abs(float(q["error_K"])) < 10 for q in pts) == 16
    limits = read(OUT / "path_verdict.csv")
    assert all(q["excluded"] == "1" and float(q["min_gap"]) > 10 for q in limits)
    assert (
        len(
            [
                q
                for q in limits
                if q["panel"] == "plot"
                and q["px"] == "4"
                and q["ratio_width"] == "0.0005"
            ]
        )
        == 2
    )
    for q in read(OUT / "path_enclosures.csv"):
        if q["derivative_check"]:
            assert float(q["derivative_check"]) < 2.0e-8
    for q in read(OUT / "missing_solid.csv"):
        if q["target"] == "751":
            assert (
                float(q["N_min"]) > 0.2
                and float(q["C_min"]) > 0.37
                and float(q["min_below_dry_Jmol"]) > 985
            )
    assert all(
        int(r["excluded"]) for r in read(OUT / "missing_NC.csv") if r["NC_feed"] == "71"
    )
    print("All checks passed.")


if __name__ == "__main__":
    main()
