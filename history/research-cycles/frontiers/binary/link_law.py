"""Infer a common exchange constant from two prescribed mixing potentials."""

from edge_contact import c, R, brentq, np, pd, FEEDS, EUT, OUT, contact, drive
from count_law import orig, M0, State
from dataclasses import dataclass
from functools import lru_cache


def link(r, d, u):
    w = np.array([u, 1 - u])
    if d == 0:
        g = (np.array(r.p) - np.log(w)) * w**2
        return g[0] - g[1]
    pure = w ** (2 - 2 / d) * np.exp(2 * np.array(r.p) / d)
    z = w - pure
    return z[0] - z[1]


@lru_cache(None)
def invert_pair(r, d):
    assert r.i in EUT
    # derivative = 2 - a [C x^(a-1) + D (1-x)^(a-1)].
    # For d>2 this derivative has a single interior minimum.
    # Random limit derivative has positive second derivative.
    lo = 1.0e-12
    hi = 1 - lo
    a, b = r.p
    cuts = [lo, hi]
    if d not in (1, 2):
        mid = 1 / (1 + np.exp(b - a))
        if d == 0:
            df = lambda u: 2 * (u * (a - np.log(u)) + (1 - u) * (b - np.log1p(-u))) - 1
            # The random-limit difference is positive at 0 and negative at 1.
            df0 = df
            df = lambda u: -df0(u)
        else:
            p = 2 - 2 / d
            df = lambda u: (
                2
                - p
                * (
                    np.exp(2 * a / d) * u ** (p - 1)
                    + np.exp(2 * b / d) * (1 - u) ** (p - 1)
                )
            )
        if df(mid) < 0:
            cuts = [lo]
            if df(lo) > 0:
                cuts.append(brentq(df, lo, mid))
            if df(hi) > 0:
                cuts.append(brentq(df, mid, hi))
            cuts.append(hi)
    roots = []
    for lo, hi in zip(cuts, cuts[1:]):
        if link(r, d, lo) * link(r, d, hi) > 0:
            continue
        u = brentq(lambda x: link(r, d, x), lo, hi, xtol=2e-15)
        if d == 0:
            W = (a - np.log(u)) / (1 - u) ** 2
        else:
            w = np.array([u, 1 - u])
            B = w ** (1 - 1 / d) * np.exp(np.array(r.p) / d)
            v = u - B[0] ** 2
            if v <= 0:
                continue
            W = np.log(v / B.prod())
        roots.append((u, W))
    if len(roots) != 1:
        return np.nan, np.nan, False
    u, W = roots[0]
    return u, W, bool(r.lo < u < r.hi)


def direct(d, W, x):
    """Dimensionless gE and x derivatives plus H/(RT) and Cp/R for constant energies."""
    y = 1 - x
    q = x * y
    if d == 0:
        return W * q, W * (1 - 2 * x), -2 * W, W * q, 0.0
    v = 2 * q / (1 + np.sqrt((1 - 2 * x) ** 2 + 4 * q * np.exp(-2 * W)))
    a = x - v
    b = y - v
    if a < 0.1 * x:
        a = v * v * np.exp(-2 * W) / b
    if b < 0.1 * y:
        b = v * v * np.exp(-2 * W) / a
    u = d * 0.5 * np.log([a / (x * x), b / (y * y)])
    g = u[0] * x + u[1] * y
    z = d * (1 / (2 - v / q) - 1) / q
    return g, u[0] - u[1], z, -d * W * v, d * W * W * 2 / (2 / v + 1 / a + 1 / b)


def pair(r, d, law, x, t):
    _, w, ok = invert_pair(r, d)
    assert ok
    g, d1, d2, h, cp = direct(d, w * r.T / t if law == "H" else w, x)
    if law == "H":
        return State(R * t * g, R * t * d1, R * t * d2, R * t * h, R * cp)
    if law == "S":
        return State(R * t * g, R * t * d1, R * t * d2, 0.0, 0.0)
    assert law == "M"
    f = orig(r, x, t)
    y = M0(r, x)
    return State(
        f.g + R * t * g - y.g * t / r.T,
        f.grad + R * t * d1 - y.grad * t / r.T,
        f.hess + R * t * d2 - y.hess * t / r.T,
        f.enthalpy,
        f.cp,
    )


@dataclass(frozen=True)
class Link(c.Canonical):
    d: int
    law: str

    @property
    def label(self):
        return f"pair{self.d}_{self.law}"

    def calc(self, s, a, x, t):
        from edge_contact import CONTACT

        r = contact(CONTACT[s, a])
        return pair(r, self.d, self.law, x[0], t).as_derivative()


def library():
    return {m.label: m for d in [0, 1, 2, 4, 6] for l in "HSM" for m in [Link(d, l)]}


def run():
    rows = []
    for i in sorted(EUT):
        r = contact(i)
        for d in (0, 1, 2, 4, 6):
            x, W, ok = invert_pair(r, d)
            if ok:
                s = pair(r, d, "H", x, r.T)
                p = s.mu(x) / (R * r.T) + np.log([x, 1 - x])
                assert (
                    np.max(abs(p - r.p)) < 1e-9
                    and abs(drive(r.s, r.a, p, r.T)[0]) < 1e-5
                )
            rows.append(
                dict(
                    id=i,
                    system=r.key,
                    d=d,
                    variable=W,
                    valid=ok,
                    predicted=x,
                    given=r.x,
                    delta=x - r.x,
                )
            )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "link_inverse.csv", index=False)
    print(f.pivot(index="system", columns="d", values="predicted").round(4))
    print(f[~f.valid])


if __name__ == "__main__":
    run()
