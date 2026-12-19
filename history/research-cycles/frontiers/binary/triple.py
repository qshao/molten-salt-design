"""Three one-sided liquidus bounds for LiCl-CsCl. All energies per formula mole."""

from edge_contact import R, np, pd, c, OUT, system, contact, brentq
from band import limits
from functools import lru_cache

PARENTS = c.ps.controls()


@lru_cache(10000)
def D(k, x, T):
    mu = PARENTS[k]("LC", "Cl", np.array([x, 1 - x]), T)
    return system("LC", "Cl", mu / (R * T), T)["L"][0] / (R * T)


def v(x, y):
    return (y - x) * (1 - (y + x) / 2)


def center(x, y):
    return x + (y - x) * (0.5 * (1 - x) - (y - x) / 3) / (1 - (y + x) / 2)


def read(i, dx=0, px=0, axis=0):
    x = c.DATA[i].x[0]
    T = c.DATA[i].t
    if i == 8:
        return x - dx, x + dx, T, T
    return (
        x - (px + axis) / 625,
        x + (px + axis) / 625,
        T - 400 * (px + axis) / 399,
        T + 400 * (px + axis) / 399,
    )


def witness(j, dt, kind, dx, px, axis):
    a0, a1, _, A = read(8, dx)
    b0, b1, B, _ = read(183, 0, px, axis)
    A += dt
    B -= dt
    if j == "pure":
        z0 = z1 = 1.0
        C = 883.0
    else:
        z0, z1, _, C = read(j, 0, px, axis)
        C += dt
    assert b1 < z0
    if A >= B:
        return None
    if isinstance(kind, str):
        assert dx == px == axis == 0
        left = D(kind, a0, A) - D(kind, a0, B)
        right = D(kind, z0, B) - D(kind, z0, C) if j != "pure" else 0
    else:
        lower, upper = kind
        left = lower * 1000 / R * (1 / A - 1 / B)
        right = upper * 1000 / R * (1 / B - 1 / C)
    if j == "pure":
        right = system("LC", "Cl", [0.0, 0.0], B)["L"][0] / (R * B)
    # If the separating crystal is Li, x_b > x_a follows from stability.
    d1 = left - np.log(b1 / a0)
    d2 = right - np.log(z0 / b1)
    l = d1 / v(a0, b1) if d1 >= 0 else -np.inf
    u = d2 / (v(b1, z0) if d2 >= 0 else v(b0, z1))
    tc = center(b1, z1) - center(a0, b0)
    L = max(0.0, (l - u) / tc)
    M = left / np.log(b1 / a0)
    return dict(
        j=j,
        dt=dt,
        thermal=kind if isinstance(kind, str) else "-".join(map(str, kind)),
        dx=dx,
        px=px,
        axis=axis,
        a_min=a0,
        b_max=b1,
        z_min=z0,
        z_max=z1,
        order=a1 < b0,
        A=A,
        B=B,
        C=C,
        left=left,
        right=right,
        M=M,
        k1_min=l,
        k2_max=u,
        span=tc,
        L=L,
    )


def constants():
    rows = []
    for dt in [0.0, 10.0]:
        B = c.DATA[183].t - dt
        r = contact(8, B - c.DATA[8].t)
        _, m, s = limits(r)
        for k, p in PARENTS.items():

            def curvature(x):
                y = np.array([1.0, -1.0])
                return 1 + x * (1 - x) * (
                    y @ p.state("LC", "Cl", np.array([x, 1 - x]), B).h @ y
                ) / (R * B)

            grid = np.linspace(0.57, 0.99, 421)
            for x in [0.58, 0.595, 0.600, 0.6256, 0.6496, 0.6752]:

                def transfer(t):
                    return (
                        -R * t * t * (D(k, x, t + 0.001) - D(k, x, t - 0.001)) / 0.002
                    )

                z = [transfer(t) for t in np.linspace(579.15, 690.0, 21)]
                rows.append(
                    dict(
                        model=k,
                        B=B,
                        x=x,
                        M=curvature(x),
                        Mmax=max(map(curvature, grid)),
                        L=m if k == "study38" else s,
                        min_heat=min(z),
                        max_heat=max(z),
                    )
                )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "triple_controls.csv", index=False)
    print(f[f.x == 0.595].round(3).to_string(index=False))


def check():
    # k linear in x, with its constant derivative attaining the bound
    rng = np.random.default_rng(98768)
    for _ in range(500):
        a, b, z = np.sort(rng.uniform(0.05, 0.98, 3))
        from scipy.integrate import quad

        c0 = rng.normal()
        h = abs(rng.normal())

        def flow(t):
            return (1 - t) * (c0 - t * h)

        est = (quad(flow, a, b)[0] / v(a, b) - quad(flow, b, z)[0] / v(b, z)) / (
            center(b, z) - center(a, b)
        )
        assert abs(est - h) < 1.0e-9
    s = witness(184, 10, "SP", 0, 0, 0)
    assert s["L"] > 1200 and s["M"] > 8


def run():
    check()
    constants()
    rows = []
    for dt in [0, 5, 10]:
        for k in ("SP", "study38", (8, 20), (6, 25), (4, 30)):
            for dx in (0.0, 0.0005, 0.0025, 0.005, 0.010):
                for px, axis in [(0, 0), (1, 0), (1, 1), (2, 2), (3, 3)]:
                    if isinstance(k, str) and (px or dx):
                        continue
                    for j in [*range(184, 193), "pure"]:
                        rec = witness(j, dt, k, dx, px, axis)
                        if rec:
                            rows.append(rec)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "triple.csv", index=False)
    top = df.loc[df.groupby(["dt", "thermal", "dx", "px", "axis"]).L.idxmax()]
    top.to_csv(OUT / "triple_max.csv", index=False)
    print(
        top[
            (top.dt == 10) & ((top.dx == 0) | (top.thermal == "8-20")) & (top.axis < 3)
        ][["thermal", "dx", "px", "axis", "j", "M", "L", "order"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
