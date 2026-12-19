"""Refine degree-six feasibility with denser necessary curvature tests."""

from context40 import OUT, save
from thermal_dual import prove
from verify_thermal import check

if __name__ == "__main__":
    out = []
    lines = []
    for order in (22, 28, 36, 42, 52):
        for lo, hi in [(450, 1500), (600, 1300), (750, 1250)]:
            r, c = prove(6, lo, hi, 0, order=order)
            print(r["test"], r["excluded"], r["N"], flush=True)
            out.append(r)
            if r["excluded"]:
                lines.extend(c)
        save(OUT / "thermal6_limits.csv", out)
        if lines:
            save(OUT / "thermal6_support.csv", lines)
    if lines:
        check("thermal6")
