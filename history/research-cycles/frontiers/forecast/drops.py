"""Three raw mixtures and two shared pure calorimeter drops, on a common molar basis."""

from heats import X, H, U, T
from moments import np, pd, OUT
from shape import linprog
from itertools import product
from certify_joint import fusionH
from fractions import Fraction as F

x = np.array(X, float)
t = np.array(T, float)
r = np.array([297.62, 297.73, 297.48])
mass = np.array([74.551, 42.394])
B = np.array([1 - x, x]).T
mix_m = B @ mass
raw = np.array([1059.07, 1216.56, 1324.74])
width = np.array([1.90, 2.71, 0.92])
ref = np.array([75030.0, 68160.0])
ur = np.array([1630.0, 1770.0])
ref_t = np.array([1070.59, 1070.57])
m = raw * mix_m
u = width * mix_m
cp_s = np.array([51.287, 48.028])
cp_l = np.array([73.597, 63.245])
tr = 1070.51
mix = m + (r - 298.15) * (B @ cp_s) + (tr - t) * (B @ cp_l)
pure = ref + (297.71 - 298.15) * cp_s + (tr - ref_t) * cp_l
janaf = np.array(
    [
        73907.0 - 73.597 * (1100 - tr),
        59693.0 + (63.911 - 0.00946 * (tr - 1000) / 2) * (tr - 1000),
    ]
)
z = x * (1 - x)


def jet(q):
    return np.array([1 - q, q, q * (1 - q)])


def regular(xm):
    A = np.array([jet(a) for a in xm])
    return np.linalg.inv(A)


def scan(A, y, dy):
    # Return common radius required in all bands.
    n = A.shape[1]
    q = linprog(
        np.r_[np.zeros(n), 1.0],
        A_ub=np.vstack([np.c_[A, -dy], np.c_[-A, -dy]]),
        b_ub=np.r_[y, -y],
        bounds=[(None, None)] * n + [(0, None)],
        method="highs",
    )
    assert q.success
    return q.fun, q.x[:-1]


def tests():
    data = []
    for name, a in [
        ("raw_fixed_pure", mix - B @ pure),
        ("reported", np.array(H)),
        ("raw_janaf", mix - B @ janaf),
        ("raw_shared", mix),
    ]:
        y = a
        dy = np.array(U) if name == "reported" else u
        shared = name == "raw_shared"
        if shared:
            y = np.r_[y, pure]
            dy = np.r_[dy, ur]
        for mode in ["zero", "SP44", "regular15200", "regular", "subregular", "rk2"]:
            Z = np.array([z, z * (2 * x - 1), z * (2 * x - 1) ** 2]).T
            deg = {"regular": 1, "subregular": 2, "rk2": 3}.get(mode, 0)
            C = Z[:, :deg]
            if shared:
                C = np.block([[B, C], [np.eye(2), np.zeros((2, deg))]])
            shift = z * (
                {"regular15200": -15200.0, "SP44": -17570.0 - 377 * x}.get(mode, 0.0)
            )
            if shared:
                shift = np.r_[shift, 0.0, 0.0]
            q, theta = scan(C, y - shift, dy)
            data.append(
                dict(
                    data=name,
                    model=mode,
                    ratio=q,
                    K=theta[0] if shared else None,
                    Li=theta[1] if shared else None,
                    W=theta[int(shared) * 2] if deg else None,
                )
            )
    return pd.DataFrame(data)


def stress():
    # Enclose a=M^{-1}[2,:] from the explicit Lagrange formula for three nodes.
    from mpmath import iv

    iv.dps = 34
    d = []
    for eps in [0.0, 0.0005, 0.001, 0.002, 0.004, 0.005, 0.01]:
        # observation at the true feed. Thermal corrections scaled with feed in that box
        def form(xx):
            y = []
            w = []
            b = []
            for i in range(3):
                v = xx[i]
                coeff = -1 / ((v - xx[(i + 1) % 3]) * (v - xx[(i + 2) % 3]))
                b.append(coeff)
                y.append(
                    (mass[0] + v * (mass[1] - mass[0])) * raw[i]
                    + (r[i] - 298.15) * (cp_s[0] + v * (cp_s[1] - cp_s[0]))
                    + (tr - t[i]) * (cp_l[0] + v * (cp_l[1] - cp_l[0]))
                )
                w.append((mass[0] + v * (mass[1] - mass[0])) * width[i])
            # Remove the same affine reference before interval summation to reduce dependency.
            return sum(
                (v - 74500 + u0 * 6800) * b0 + abs(b0) * w0
                for b0, v, u0, w0 in zip(b, y, xx, w)
            ), sum(
                (v - 74500 + u0 * 6800) * b0 - abs(b0) * w0
                for b0, v, u0, w0 in zip(b, y, xx, w)
            )

        cells = 4 if eps else 1
        grid = [np.linspace(v - eps, v + eps, cells + 1) for v in x]
        spans = [
            form([iv.mpf([u[i], u[i + 1]]) for i, u in zip(ix, grid)])
            for ix in product(range(cells), repeat=3)
        ]
        maxval = max(float(a.b) for a, b in spans)
        minval = min(float(b.a) for a, b in spans)
        samples = np.array([form(xx) for xx in product(*grid)])
        d.append(
            dict(
                eps=eps,
                outer_lo=minval,
                inner_lo=min(samples[:, 1]),
                inner_hi=max(samples[:, 0]),
                outer_hi=maxval,
            )
        )
    return pd.DataFrame(d)


def run():
    df = pd.DataFrame(
        dict(
            x=x,
            J_per_mol=m,
            width=u,
            mix=mix,
            fixed=mix - B @ pure,
            janaf=mix - B @ janaf,
            quoted=H,
            U=U,
            independent_rss=np.sqrt(u**2 + (B**2) @ (ur**2)),
            box=u + B @ ur,
        )
    )
    print(df.round(2).to_string(index=False))
    df.to_csv(OUT / "raw.csv", index=False)
    rows = tests()
    rows.to_csv(OUT / "raw_families.csv", index=False)
    print(rows.round(3).to_string(index=False))
    A = regular(x)
    print(
        "target pure, W",
        A @ mix,
        abs(A) @ u,
        "weights",
        A[-1],
        "pure refs",
        pure,
        janaf,
    )
    cov = np.diag(u**2) + B @ np.diag(ur**2) @ B.T
    assert np.allclose(A[-1] @ B, 0.0)
    print("corr", cov / np.sqrt(np.outer(cov.diagonal(), cov.diagonal())))
    print("shift W if Cp mix 10", 10 * abs(A[-1]) @ abs(t - tr))
    d = stress()
    print(d.round(2).to_string(index=False))
    d.to_csv(OUT / "raw_stress.csv", index=False)


if __name__ == "__main__":
    run()
