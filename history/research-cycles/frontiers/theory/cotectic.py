from interval import *
from independent import heat
from functools import lru_cache
from base import vertices


@lru_cache(None)
def Hb(lo, hi):
    return thermal(N, lo)[1], thermal(N, hi)[1]


def heats(x, l, h):
    lo, hi = I(l), I(h)
    A, B = Hb(l, h)
    d, k, eta, _, _, _, C = coefficients(N)
    rad = dot(d, [a * b for a, b in zip(x, k)]) / dot(x, k)
    radial = [eta * k[i] * (d[i] - rad) ** 2 / 2 for i in range(3)]
    row = mv([[I([u.a, v.b]) for u, v in zip(a, b)] for a, b in zip(A, B)], x)
    pair = dot(x, row) / 2
    x2 = [v**2 for v in x]
    D = mv(C, x)
    E = mv(list(zip(*C)), x2)
    block = dot(x2, D)
    out = []
    for i, (_, a, b, c, e, k0) in enumerate(standards(N)):
        z = radial[i] + row[i] - pair + 2 * x[i] * D[i] + E[i] - 2 * block
        assert -2 * c * hi - e > 0 and k0 <= 0
        out.append(
            z
            + a
            + I(
                [
                    (-c * lo * lo - e * lo + 2 * k0 / lo).a,
                    (-c * hi * hi - e * hi + 2 * k0 / hi).b,
                ]
            )
        )
    return out


from thermal import build, trial, TemporaryDirectory
from itertools import product


def slab(n, v, lo, hi, m, M):
    x = [n, (1 - n) * v, (1 - n) * (1 - v)]
    h = heats(x, lo, hi)
    V = v * (1 - v)
    mean = (M + m) / 2
    half = (M - m) / 2
    rho = half / sqrt(m * M)
    coeff = {
        "hN_low": down(h[0]),
        "hN_high": up(h[0]),
        "hK_low": down(h[1]),
        "hCs_low": down(h[2]),
    }
    for key, w, H in vertices(N):
        if key == "N":
            continue
        w = list(map(dec, w))
        tau = w[1] - v * (1 - w[0])
        A = dot(w, h) - dec(H) - h[0] * (w[0] - n) / (1 - n)
        J = abs(tau) * h[0] * sqrt(n / V) / (1 - n)
        margin = A - rho * J
        assert margin > 0, (key, n, v, lo, hi, margin)
        q = abs(tau) / V
        coeff[key + "_margin"] = down(margin)
        # Sharp support of the 2 by 2 Schur complement and tilt ellipse.
        a = A.a
        b = J.b
        beta = q * (mean * a + half * sqrt(a * a + b * b)) / (a * a - (rho * b) ** 2)
        coeff[key + "_beta"] = up(beta)
    return coeff


def table(m=I(".265"), M=I("1.675"), vlow=384, vhigh=403, step=5, dn=5, dv=5):
    rows = []
    for l in range(830, 1050, step):
        for j in range(0, 430, dn):
            n = I([j, j + dn]) / 1000
            for k in range(vlow, vhigh, dv):
                v = I([k, min(k + dv, vhigh)]) / 1000
                f = slab(n, v, l, l + step, m if l < 900 else I(".26"), M)
                rows.append(dict(n=j + dn, v=k, low=l, **f))
    df = pd.DataFrame(rows)
    assert min(df.hN_low) > 0 and min(df.hK_low) > 0 and min(df.hCs_low) > 0
    return df


def thermal_check():
    rows = []
    with TemporaryDirectory() as tmp:
        exe = build(tmp)
        for b in [-0.0349, 0.0749]:
            for j in range(830, 1050, 5):
                r = trial(
                    exe,
                    N,
                    j,
                    j + 5,
                    937.671568627451,
                    b if b > 0 or j < 900 else -0.0399,
                )
                assert r["success"] == 1
                rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "cotectic_thermal.csv", index=False)


def test(f):
    print(f.min().round(2))
    for n in [240, 280, 295, 310, 340, 400, 430]:
        g = f[(f.n <= n) & (f.low >= 830) & (f.low <= 870)]
        print(
            n,
            g.hN_high.max(),
            g[["K_beta", "C_beta", "NK_beta", "KC_beta"]].max().values
            * (8.315 * 870**2),
        )


if __name__ == "__main__":
    f = table()
    f.to_csv(OUT / "cotectic_slab.csv", index=False)
    test(f)
    thermal_check()
