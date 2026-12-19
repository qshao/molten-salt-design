"""Necessary composition sensitivity of any smooth normalized Gibbs selector."""

from hull41 import options
from face_exchange import series
from context41 import OUT, read, save
import numpy as np


def run():
    data = {i: (s, a, x, t) for i, s, a, x, t in series()}
    out = []
    for z in read(OUT / "hull41.csv"):
        if z["B_K"] != "10" or z["excluded"] != "1":
            continue
        i = z["id"]
        s, a, x, t = data[i]
        T = t + int(z["side"]) * 10
        margin = float(z["margin_Jmol"])
        g, q = options(s, a, x, T)
        for face, m in [
            ("all", np.ptp(g @ x) + np.ptp(q @ x)),
            ("fixed_pairs", np.ptp(g @ x)),
        ]:
            # For any active solid y, total-variation distance to x is <=1-min(x).
            # For a hot failure it suffices to test the specific preceding witness.
            distance = (
                1 - min(x)
                if z["side"] == "-1"
                else np.abs(np.fromstring(z["y"], sep="/") - x).sum() / 2
            )
            if m < 1e-8:
                m = 0.0
            needed = margin / (m * distance) if m else float("inf")
            out.append(
                dict(
                    id=i,
                    solid=z["solid"],
                    system=z["system"],
                    T_K=T,
                    side=z["side"],
                    option=face,
                    margin=margin,
                    span=m,
                    distance=distance,
                    min_TV=needed,
                    min_logit_contrast=4 * needed,
                )
            )
    save(OUT / "selector41.csv", out)
    for z in out:
        if (
            z["id"] in ["D17", "D18", "524", "523", "751", "665", "119"]
            and z["solid"] == "2500"
        ):
            print(
                z["id"],
                z["option"],
                round(z["min_TV"], 3),
                round(z["min_logit_contrast"], 2),
            )
    print(max((z["min_TV"], z["id"]) for z in out if z["option"] == "all"))


if __name__ == "__main__":
    run()


def dry():
    from context41 import envelope

    out = []
    for i, s, a, x, t in series():
        for W in [2500, "collective"] if "R" in s and "K" in s and a == "F" else [2500]:
            for b in [10, 12, 14, 16, 18, 20, 25, 30, 40]:
                g, q = options(s, a, x, t + b)
                support, active, gap = envelope(s, a, x, t + b, W)
                v = min(g @ x) + min(q @ x) - support @ x
                if v <= 1e-3:
                    break
                out.append(
                    dict(
                        id=i,
                        system=s + "-" + a,
                        T=t,
                        solid=W,
                        B_K=b,
                        margin=v,
                        residual=gap,
                        assemblage=" | ".join(
                            f"{k} {w:.10f} " + "/".join(f"{a:.10f}" for a in y)
                            for k, w, y in active
                        ),
                    )
                )
    save(OUT / "selector_dry.csv", out)
    for r in out:
        if r["B_K"] == 10:
            print(r["id"], r["solid"], r["margin"])


if __name__ == "__main__":
    dry()
