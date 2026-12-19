"""Bounds from the transfer spectrum at both optimized fields."""

from loops import *


def bounds():
    rows = []
    for i, t in [
        (15, 861.2),
        (15, DATA[751].t - 10),
        (751, DATA[751].t - 10),
        (524, 904.15),
        (741, DATA[741].t),
    ]:
        s = DATA[i].s
        x = np.array(DATA[i].x)
        for n in [3, 4]:
            for k in ["net", "pol", "el"]:
                d, E = energy(s, "F", k)
                z = {}
                q = raw(x, E, t, n, True, z)
                assert z["chain"] - 1e-7 <= q.g <= z["ring"] + 1e-7
                c = project(x, d, E, t, n, "dist")
                rows.append(
                    dict(
                        id=i,
                        T=t,
                        n=n,
                        energy=k,
                        **z,
                        raw_g=q.g,
                        g=c.g,
                        mu_first=c.mu(x)[0],
                        mu_last=c.mu(x)[-1],
                        H=c.enthalpy,
                        Cp=c.cp,
                    )
                )
    save(OUT / "spectrum.csv", rows)


if __name__ == "__main__":
    bounds()
