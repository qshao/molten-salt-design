"""Adversarial checks on the new excess term and full liquid."""

from loops import *


def clone():
    rows = []
    for n in [3, 4]:
        for kind in ["net", "el", "pol"]:
            for a in ["F", "Cl"]:
                d, E = energy("LKC", a, kind)
                for ext in ["dist", "half"]:
                    for t in (650.0, 1100.0):
                        x = np.array([0.25, 0.3, 0.45])
                        J = np.array([0, 0, 1, 2])
                        y = np.array([0.09, 0.16, 0.3, 0.45])
                        raw(x, E, t, n, True)
                        Z = raw(x, 0 * E, t, n, True)
                        U = tangent(x)
                        assert (
                            max(abs(Z.mu(x))) < 1e-7
                            and np.max(abs(U.T @ Z.h @ U)) < 1e-7
                            and abs(Z.enthalpy) + abs(Z.cp) < 1e-8
                        )
                        for k in [1, 2]:
                            p = np.ones(k) / k
                            D = project(p, d[:k], E[:k, :k], t, n, ext)
                            assert (
                                max(abs(D.mu(p))) < 1e-6
                                and abs(D.enthalpy) + abs(D.cp) < 1e-7
                            )
                        z = project(x, d, E, t, n, ext)
                        r = project(y, d[J], E[np.ix_(J, J)], t, n, ext)
                        V = tangent(y)
                        dh = V.T @ (r.h - z.h[np.ix_(J, J)]) @ V
                        diff = max(abs(r.mu(y) - z.mu(x)[J]))
                        rows.append(
                            dict(
                                n=n,
                                kind=kind,
                                ext=ext,
                                halide=a,
                                T=t,
                                dg=r.g - z.g,
                                dmu=diff,
                                dh=np.max(abs(dh)),
                                dH=r.enthalpy - z.enthalpy,
                                dCp=r.cp - z.cp,
                            )
                        )
                        if ext == "dist":
                            assert (
                                max(abs(v) for v in list(rows[-1].values())[5:]) < 1e-6
                            )
    save(OUT / "clone.csv", rows)


def plane(ms):
    rows = []
    alt = []
    for r in read(OUT / "temperatures.csv"):
        if not r["id"].isdigit() or int(r["n_cations"]) < 3:
            continue
        i = int(r["id"])
        q = DATA[i]
        name = r["model"]
        m = ms[name]
        t = float(r["predicted_K"])
        x = np.array(q.x)
        s = q.s
        a = q.a
        if a == "F" and "K" in s and "R" in s:

            def st(v):
                return ps.states(s, a, m(s, a, x, v), v, "collective")

            v = brentq(lambda v: max(z[0] for z in st(v).values()), 450.0, 1550.0)
            l = st(v)
            alt.append(
                dict(
                    model=name,
                    id=i,
                    baseline=t - q.t,
                    collective=v - q.t,
                    phase=max(l, key=lambda k: l[k][0]),
                )
            )
        if name.endswith("half"):
            continue
        for tv, where in [(t, "root"), (q.t, "target")]:
            state = m.state(s, a, x, tv)
            U = tangent(x)
            w, V = np.linalg.eigh(U.T @ state.h @ U)
            curv = 1 + w[0] / (R * tv)
            h = U @ V[:, 0]
            h *= 0.1 / max(abs(h / x))
            left = x - h
            right = x + h
            assert max(abs(0.5 * (left + right) - x)) < 1e-12 and abs(h.sum()) < 1e-12

            def gp(y):
                return m.state(s, a, y, tv).g + R * tv * (y @ np.log(y))

            delta = 0.5 * (gp(left) + gp(right)) - gp(x)
            small = 0.5 * (gp(x + 0.1 * h) + gp(x - 0.1 * h)) - gp(x)
            tiny = 0.5 * (gp(x + 0.01 * h) + gp(x - 0.01 * h)) - gp(x)
            assert abs(tiny / (0.5 * 0.01**2 * R * tv * (h @ (h / x))) - curv) < 0.005
            mu = m(s, a, x, tv)
            solids = ps.states(s, a, mu, tv)
            drive = max(z[0] for z in solids.values())
            if where == "root":
                assert abs(drive) < 1e-4
            rows.append(
                dict(
                    model=name,
                    id=i,
                    s=s,
                    a=a,
                    where=where,
                    T=tv,
                    curv=curv,
                    split_J=delta,
                    split_1pct=small,
                    split_01pct=tiny,
                    drive=drive,
                    pure_margin=min(-mu),
                    x=" ".join(map(str, x)),
                    h=" ".join(map(str, h)),
                )
            )
    save(OUT / "splits.csv", rows)
    save(OUT / "alternative.csv", alt)


def folds():
    e = errors(OUT)
    costs = {k: (5 if k == "core" else 10) for k in e}
    cv(
        {
            k: v
            for k, v in e.items()
            if k in ("study38", "core") or k.startswith("core_") and k.endswith("dist")
        },
        OUT,
        costs,
    )
    # Additional comparison with the archived parent, kept separate.
    d = OUT / "diagnostic"
    d.mkdir(exist_ok=True)
    cv(
        {
            k: v
            for k, v in e.items()
            if k == "study38" or k.startswith("diag_") and k.endswith("dist")
        },
        d,
    )


if __name__ == "__main__":
    clone()
    folds()
    plane(models())
