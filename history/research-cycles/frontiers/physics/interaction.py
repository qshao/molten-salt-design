"""Upper gap for an interacting mixture of groups, plus elementary sharp controls."""

from scarce import I, IR, dec, down, up, gap, PATH, log, exp, threshold, pd, np
from scipy.optimize import brentq

RT = IR * I("904.15")


def f(q, w):
    # Concave in q in (0,1)
    return -(1 - q) * log(1 - q) / q + w * q * (1 - q)


def df(q, w):
    return (q + log(1 - q)) / q**2 + w * (1 - 2 * q)


def sup_bound(n, z, w, b=1):
    """Outward upper bound from a tangent to a strictly concave function."""
    assert n >= b and n * z < 1 and w >= 0
    r = 1 / z - n
    left = b / (r + b)
    right = n * z
    if n == b:
        return f(right, w) / r, right
    if df(left, w).b < 0:
        return f(left, w) / r, left
    if df(right, w).a > 0:
        return f(right, w) / r, right

    def cand(q):
        return (q + np.log1p(-q)) / q**2 + float(w.mid) * (1 - 2 * q)

    q = dec(brentq(cand, 1e-4, 0.9))
    # Only a trial point in (0,1) is needed.
    linear = df(q, w) * (I([left.a, right.b]) - q)
    return (f(q, w) + I([0, max(0, linear.b)])) / r, q


def failure(n, z, p, b=1):
    """W*RT lower requirement in J/mol groups at 904.15 K. Endpoint checks."""
    if sup_bound(n, z, I(0), b)[0] >= p:
        return 0.0, 0.0
    lo = 0
    hi = 1000000000
    while hi - lo > 1:
        m = (lo + hi) // 2
        if sup_bound(n, z, I(m) / 100 / RT, b)[0].b < p.a:
            lo = m
        else:
            hi = m
    u, q = sup_bound(n, z, I(lo) / 100 / RT, b)
    assert u.b < p.a
    qq = I([max((b / (1 / z - n + b)).b, min(q.a, (n * z).a))] * 2) if n != b else n * z
    assert (f(qq, I(hi) / 100 / RT) / (1 / z - n)).a > p.b
    return lo / 100, float(q.mid)


def controls():
    rows = []
    for n in (1, 2, 4, 6, 8, 10, 12):
        for z in (0.02, 0.05, 0.07):
            # Pure A and B and A_(n-1)B with G excess = -w q(1-q).
            # For n=1 use A and B alone.
            for b in sorted(set((1, n))):
                for w in [0.0, 0.3, 2.0]:
                    for eps in [0.0] if n == 1 else [1e-3, 1e-7, 1e-11]:
                        # conditional probability epsilon of pure B given B present
                        # choose pure B group of size n, others n, A size b
                        k = 1 + eps * (n - 1)
                        q = b * z / (k - (n - b) * z)
                        r = b * (1 - q) + n * q
                        assert abs(q * k / r - z) < 1e-12
                        ma = (np.log1p(-q) - w * q * q) / b
                        # Pure B has count n. For n=1 there is no mixed group.
                        mb = (np.log(q * (eps if n > 1 else 1)) - w * (1 - q) ** 2) / n
                        P = (
                            np.array([1 - q, q * eps, q * (1 - eps)])
                            if n > 1
                            else np.array([1 - q, q])
                        )
                        a = np.zeros(len(P))
                        if n > 1:
                            a[2] = np.log(P[2]) - w * (1 - q) ** 2 - (n - 1) * ma - mb
                        g = (P @ (np.log(P) - a) - w * q * (1 - q)) / r
                        assert abs(g - (1 - z) * ma - z * mb) < 1e-12
                        U, _ = sup_bound(n, dec(z), dec(w), b)
                        slack = up(U) + ma
                        assert slack >= -1e-12
                        if w == 0 and eps <= 1e-10:
                            assert slack < 1e-9
                        rows.append(
                            dict(n=n, z=z, b=b, w=w, eps=eps, q=q, phi=-ma, slack=slack)
                        )
    pd.DataFrame(rows).to_csv(PATH / "sharp.csv", index=False)
    return len(rows)


def run():
    print("controls", controls())
    rows = []
    for U in [930.15, 938.15, 940.15, 948.15]:
        for B in [0, 5000, 10000]:
            for permille in [50, 55, 60]:
                z = I(permille) / 1000
                for solid in ["pure", "one_percent"]:
                    loss = I(0) if solid == "pure" else -log(I(".99"))
                    p = min(gap(U, 904.15, B)) - loss
                    for n in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16]:
                        for b in sorted(set((1, n))):
                            u = threshold(n, z, b)
                            k = max(0.0, down(p / u - 1))
                            val, q = failure(n, z, p, b)
                            rows.append(
                                dict(
                                    U=U,
                                    B=B,
                                    permille=permille,
                                    solid=solid,
                                    cap=n,
                                    minimum=b,
                                    phi=down(p),
                                    ideal_ceiling=up(u),
                                    kappa_min=k,
                                    W_min_Jmol_groups=val,
                                    limiting_q=q,
                                )
                            )
    f0 = pd.DataFrame(rows)
    f0.to_csv(PATH / "interaction.csv", index=False)
    print(
        f0.query(
            "U==938.15 & B==5000 & permille==50 & minimum==1 & cap<=9", engine="python"
        )
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
