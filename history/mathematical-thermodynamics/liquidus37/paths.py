"""Additional composition paths and alternative abscissa interpretations."""

import numpy as np
from study37 import LAWS, save, upper, section, pixels, rms
from exchange import add, DATA


def run():
    add()
    rows = []
    for name, law in LAWS.items():
        for i in np.linspace(0, 0.10, 151):
            x = np.r_[np.array(DATA[12].x) * (1 - i), i]
            t, k = (
                upper(law, "LNKC", "F", x) if i > 0 else upper(law, "LNK", "F", x[:3])
            )
            rows.append(dict(law=name, x=100 * i, T=t, first=k))
    save("host", rows)
    sensitivity = []
    for p in ("6a", "6b"):
        for scenario in ("S5", "printed", "reversed", "swapped"):
            for name in ("JV12", "SP", "global_rule"):
                err = []
                for tag, s, case, e, z, _, _, t, *rest in pixels():
                    if tag == p and case == scenario and e == "upper":
                        pred, k = upper(LAWS[name], s, "F", section(p, z, case))
                        err.append(pred - t)
                sensitivity.append(
                    dict(
                        panel=p,
                        case=scenario,
                        law=name,
                        rms=rms(err),
                        peak=max(abs(np.array(err))),
                        passes=sum(abs(np.array(err)) < 10),
                    )
                )
    save("axes", sensitivity)
    test = []
    x = section("8b", 0.35)
    for name, law in LAWS.items():
        t, k = upper(law, "LKC", "F", x)
        test.append(dict(law=name, Li=x[0], K=x[1], Cs=x[2], T=t, first=k))
    save("discriminator", test)


if __name__ == "__main__":
    run()
