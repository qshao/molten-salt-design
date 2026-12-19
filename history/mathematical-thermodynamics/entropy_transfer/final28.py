"""Hold the observation lists fixed for the four-component model and ablations."""

from dataclasses import replace
import numpy as np
from base28 import save, metrics, SCORE
from isolated28 import K4, controls
from transfer28 import score_at, at_tie, START
from pathscores import MAIN, PANELS
from panels28 import arrays, evaluate, CUTS
from competition import highest
from controls28 import two

FAMILIES = {
    "trace": MAIN,
    "fixed": replace(MAIN, gate="fixed"),
    "dipole": replace(MAIN, gate="dipole"),
    "pair": replace(MAIN, scope="pair"),
    "off": replace(MAIN, response="off"),
    "contrast": replace(MAIN, response="born"),
    "double": replace(MAIN, response="large:optical:12x2"),
    "compound": replace(MAIN, middle="D"),
    "standards": replace(MAIN, middle="D", reference="D"),
    "joint": replace(MAIN, ss="joint"),
}


def main():
    points, summary, contacts, ties, cuts = [], [], [], [], []

    def score(name, k, lab, x, z, pix=None):
        j = np.argmax(abs(z))
        end = ["", ""] if pix is None else metrics(pix)[::4]
        summary.append(
            [
                name,
                k,
                lab,
                len(z),
                *metrics(z),
                float(x[j]),
                z[j],
                sum(abs(z) > 20),
                sum(abs(z) > 50),
                *end,
            ]
        )

    for name, q in FAMILIES.items():
        for k, n, x, t in controls():
            c = q.crust(k)
            v, i, y, h = highest(c.prepare(two(x)), lo=550.0, scan=True)
            score(name, k, n, x, v - t)
            points.extend(
                [name, k, n, a, b, u, u - b, c.phases[j], r]
                for a, b, u, j, r in zip(x, t, v, i, h, strict=True)
            )
        for k in K4:
            c = q.crust(k)
            assert c.model.count <= 10
            if k != "LNKC":
                for r, x, t, e, p, y, h, g, j in score_at(c):
                    contacts.append(
                        [name, k, r["source"], r["event"], *x, t, t + e, e, p, h, g, j]
                    )
            for branch, *_ in START[k]:
                lab, z, status = at_tie(c, branch)
                row = [name, k, c.model.count, branch, " ".join(lab), status]

                def fill(v):
                    return list(v) + [""] * (4 - len(v))

                if z is not None:
                    row += [
                        z["kind"],
                        *fill(z["x"]),
                        z["t"],
                        *fill(z["amounts"]),
                        z["amounts"] @ z["latent"],
                        z["spill"],
                        np.max(
                            abs(
                                c.prepare(z["x"])(z["t"])[
                                    [c.phases.index(tag) for tag in lab]
                                ]
                            )
                        ),
                    ]
                else:
                    row += [""] * 13
                ties.append(row)
        parts = []
        for k in ("LNC", "LKC", "NKC"):
            rows = [
                r for r in PANELS if r[1] == k and r[3] in ("upper", "extra", "DSC")
            ]
            x, y, lab = arrays(rows)
            t, ph, z, b = evaluate(q.crust(k), x, y, lab)
            for r, d, s, p, j in zip(lab, y, t, ph, range(len(x)), strict=True):
                cuts.append(
                    [
                        name,
                        *r,
                        *x[j, 0],
                        rows[j][4],
                        d[0],
                        s[0],
                        p,
                        z[j],
                        s[1],
                        s[2],
                        b[j],
                    ]
                )
            u = lab[:, 3] == "upper"
            parts.append([lab[u], x[u, 0, 0], z[u], b[u]])
            for cut in CUTS if k == "LNC" else ["printed"]:
                idx = u & (lab[:, 2] == cut)
                score(name, k, "panels_" + cut, x[idx, 0, 0], z[idx], b[idx])
                for p in np.unique(lab[idx, 0]):
                    use = idx & (lab[:, 0] == p)
                    score(name, k, p + "_" + cut, x[use, 0, 0], z[use], b[use])
        lab, a, z, b = map(np.concatenate, zip(*parts, strict=True))
        for cut in CUTS:
            u = (lab[:, 1] != "LNC") | (lab[:, 2] == cut)
            score(name, "all", "panels_" + cut, a[u], z[u], b[u])
        groups = np.array(
            [(r[4], r[9]) for r in contacts if r[0] == name and r[3] != "cooling"]
        )
        score(name, "all", "contacts", *groups.T)
    save(
        "final_scores",
        "model sys data n " + SCORE + " worst_a signed gt20 gt50 pixel_rms pixel_peak",
        summary,
    )
    save("final_binary", "model sys group a T pred err phase latent", points)
    save(
        "final_contacts",
        "model sys source event a b c T pred err phase latent max_drive controlling",
        contacts,
    )
    save(
        "final_ties",
        "model sys count branch phases status reaction a b c d T n1 n2 n3 n4 change spill residual",
        ties,
    )
    save(
        "final_panels",
        "model panel sys cut type a b c axis y pred phase err pred_lo pred_hi favorable",
        cuts,
    )


if __name__ == "__main__":
    main()
