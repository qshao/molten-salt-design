"""Control on recovered K using a single binary competitor and pure solid caps."""

import numpy as np
from scipy.optimize import brentq
from context41 import save, OUT, drives, R
from mixed_vapor import compute, reference, evaluate, variants
from interval41 import g_and_tangent, lit, I, val


def largest(t, name, cs, level="MP2", cs_k=2, change=0.0):
    # The K-Cs dimer is the only mixed Cs species that can raise K here.
    d = drives("LNKC", "F", np.zeros(4), t)
    pure = -np.array([d[k] for k in "LNKC"]) / (R * t)
    pure[3] = min(pure[3], np.log(cs / reference("Cs", t)[0]))
    x = np.array([0.39, 0.61])
    g = x @ variants()[name]("LK", "F", x, t)
    f = (g + change) / (R * t)
    v = pure[[0, 2]]
    if x @ v <= f:
        corners = [pure]
    else:
        corners = []
        for i in [0, 2]:
            q = pure.copy()
            q[i] += (f - x @ v) / x[i // 2]
            corners.append(q)
    scores = []
    for q in corners:
        y, u, dd, mixed = evaluate(np.exp(q), t, level, cs_k)
        scores.append((y[2], q, u[2], 2 * dd[2], mixed))
    return max(scores, key=lambda s: s[0]), g


def run():
    results = []
    roots = []
    for r in compute()[:2]:
        for name in ("study38", "SP"):
            for level in ("MP2", "HF", "printed", "classical"):
                for cs_k in (0, 2):

                    def difference(t):
                        return largest(t, name, r["Cs"], level, cs_k)[0][0] - r["K"]

                    t0 = brentq(difference, 825.0, 975.0)
                    k = largest(900.0, name, r["Cs"], level, 0.0)[0]
                    ks = largest(900.0, name, r["Cs"], level, 2.0)[0]

                    # The winning endpoint can switch. Solve over both.
                    def d(m):
                        return largest(900.0, name, r["Cs"], level, m)[0][0] - r["K"]

                    minimum = brentq(d, 0.0, 200.0) if d(0.0) < 0 else 0.0
                    roots.append(
                        dict(
                            sheet=r["sheet"],
                            model=name,
                            gas=level,
                            KCs=cs_k,
                            lower_T=t0,
                            required_KCs=minimum,
                            cap0=k[0],
                            cap2=ks[0],
                        )
                    )
                    for t in (885.0, 900.0, 915.0):
                        (p, loga, m, d, mix), g = largest(t, name, r["Cs"], level, cs_k)
                        exact = g_and_tangent(
                            "LK", [lit(".39"), lit(".61")], I(t), name
                        )
                        assert abs(g - val(exact)) < 1e-7
                        assert (
                            abs(m + d + mix["LiK"] + mix["NaK"] + mix["KCs"] - p)
                            < 1e-12
                        )
                        results.append(
                            dict(
                                sheet=r["sheet"],
                                model=name,
                                gas=level,
                                KCs=cs_k,
                                T=t,
                                cap=p,
                                K_obs=r["K"],
                                deficit=r["K"] - p,
                                liquid_g=g,
                                **dict(zip(["aLi", "aNa", "aK", "aCs"], np.exp(loga))),
                                KF=m,
                                K2F2_equiv=d,
                                LiK=mix["LiK"],
                                NaK=mix["NaK"],
                                KCs_equiv=mix["KCs"],
                            )
                        )
    save(OUT / "pressure_face.csv", results)
    save(OUT / "pressure_face_roots.csv", roots)


if __name__ == "__main__":
    run()
