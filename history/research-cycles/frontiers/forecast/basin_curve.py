"""Evaluate the exact piecewise witness and its caloric and phase implications."""

from certify_basin import points, D, piecewise
from local import np, pd, OUT, brentq, drive, R, contact, tm, parent, fusion
import json


def curve():
    tab = json.loads((OUT / "basinproof.json").read_text())["solution"]
    t = np.array(tab["knots"])
    k0 = tab["start"]
    v = np.array(tab["slopes"])
    h = np.diff(t)
    k = np.r_[k0, k0 + np.cumsum(h * v)]
    i0 = np.r_[0.0, np.cumsum(h * (k[:-1] + h * v / 2))]
    i1 = np.r_[0.0, np.cumsum(t[:-1] * np.diff(i0) + h * h * (k[:-1] / 2 + h * v / 3))]

    def evaluate(x):
        i = min(len(t) - 2, t.searchsorted(x, side="right") - 1)
        u = x - t[i]
        a = u * (k[i] + u * v[i] / 2)
        b = i1[i] + t[i] * a + u * u * (k[i] / 2 + u * v[i] / 3)
        return np.array([-b, i0[i] + a - b - i0[-1] + i1[-1]]), k[i] + v[i] * u

    return evaluate


def run():
    r = contact(7)
    g = curve()

    def allT(x):
        a, h = g(x)

        def T(s):
            if s == x:
                return tm(r, s)
            if (1 - s) == x:
                return 0.0
            dr = lambda t: drive(r, s, x, t, "cal") + a[s]
            if dr(600.0) < 0:
                return 0.0
            return brentq(dr, 600.0, 1100.0)

        return T(0), T(1)

    e = brentq(lambda x: np.diff(allT(x))[0], 0.58, 0.586, xtol=1.0e-14)
    u = max(allT(e))
    print("invariant", e, u)
    x0 = np.array([float(x) for x, T in points.values()])
    rows = []
    for x in np.unique(np.r_[np.linspace(0.0, 1.0, 2001), e, x0]):
        K, L = allT(x)
        T = max(K, L)
        assert 600 < T < 1100
        s = int(L > K)
        p, z = g(x)
        f = p @ [1 - x, x]
        m = parent(r, "cal", x, T)
        h = fusion(r.s[1 - s], "Cl", T) + m.mu(x)[1 - s]
        d = z + m.hess / (R * T)
        C = 1 + x * (1 - x) * d
        speed = (
            R * T * T * (s - x) * C / (h * x * (1 - x))
            if 0 < x < 1
            else R * T * T / h * (2 * s - 1)
        )
        rows.append(
            dict(
                x=x,
                T=T,
                phase=r.s[1 - s],
                factor=C,
                transfer=h,
                slope=speed,
                corr=f,
                k=z,
                A=p[1],
                B=p[0],
                H=m.enthalpy,
                G=m.g + R * T * f,
                S=-R * f,
            )
        )
    A = pd.DataFrame(rows)
    A.to_csv(OUT / "basin_curve.csv", index=False)
    print(A[["T", "factor", "transfer", "G", "S"]].agg(["min", "max"]))
    assert (A[A.x <= e]["T"].diff().dropna() <= 1e-10).all()
    assert (A[A.x >= e]["T"].diff().dropna() >= -1e-10).all()
    a = []
    for i, (x, t) in points.items():
        T = max(allT(float(x)))
        a.append(
            dict(id=i, x=float(x), obs=float(t), pred=T, error=T - float(t), width=2.0)
        )
    X = pd.DataFrame(a)
    X.to_csv(OUT / "basin_interior.csv", index=False)
    assert max(abs(X.error)) < 2.0
    print("RMS/worst", np.sqrt(np.mean(X.error**2)), max(abs(X.error)))
    print("pure", tm(r, 1) - 880.15, tm(r, 0) - 1047.15)


if __name__ == "__main__":
    run()
