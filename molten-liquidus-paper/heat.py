"""Changes allowed in partial enthalpy while retaining the invariant isotherm constraints."""

from analysis import OUT, LIQUIDS, R
from bounds import window
import numpy as np
import pandas as pd


def run():
    d = pd.read_csv(OUT / "states.csv", dtype={"id": str}).set_index("id")
    result = []
    for k, ids, tol in [
        ("NC-F", ["57", "68", "55"], 23.48),
        ("NC-F", ["57", "79", "55"], 23.48),
        ("NR-F", ["O6"], 10.0),
    ]:
        p = LIQUIDS[k]
        for strain in [True, False]:
            for dx in [0, 0.002, 0.005]:
                z = d.loc[ids]
                signs = np.array([1, -1, 1])[: len(z)]
                lim = z.observed.to_numpy() - signs * tol
                x = z.x.values + signs * dx
                f = np.array([window(k, 0, u, t, strain) for u, t in zip(x, lim)])
                b = (1 / p["T_e"] - 1 / lim) / R
                margins = np.diff(np.r_[0, f, 0]) * np.r_[signs, -1]
                loss = np.r_[0, b] + np.r_[b, 0]
                crit = margins / loss
                result.append(
                    dict(
                        system=k,
                        ids=" ".join(ids),
                        tol=tol,
                        strain=strain,
                        shift=dx,
                        first=crit[0],
                        second=crit[1],
                        third=crit[2] if len(z) > 1 else np.nan,
                        last=crit[-1],
                        critical=min(crit),
                        limiting_step=1 + np.argmin(crit),
                    )
                )
    s = pd.DataFrame(result)
    s.to_csv(OUT / "enthalpy.csv", index=False)
    print(s.round(6).to_string(index=False))


if __name__ == "__main__":
    run()
