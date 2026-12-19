"""Matched composition control for the enthalpy inequality at equimolar LiF-KF."""

from local import HERE, contact, drive, parent, fusion, R, np, pd, OUT
from scipy.optimize import root
from itertools import combinations

source = HERE.parents[2] / "mathematical-thermodynamics/overlap36/inputs/beilmann.csv"
data = pd.read_csv(source).query("j==2 & xLi==.5")
T0 = 765.15
r = contact(1)
scale = 42.1 * 4.184
latent = 93 * scale


def liquid(T):
    t = T - 273.15
    return scale * (-23.8 + 0.5839 * t - 0.0001028 * t * t)


def solid(T):
    t = T - 273.15
    return scale * (-2.3 + 0.2817 * t + 0.0000382 * t * t)


def cp(T):
    return scale * (0.5839 - 0.0002056 * (T - 273.15))


def hermite(T, vals):
    p = (T - 700) / 100.0
    a, b, l, u = vals
    return (
        a * (1 - p) ** 2 * (1 + 2 * p)
        + b * p * p * (3 - 2 * p)
        + 100 * p * (1 - p) * (l * (1 - p) - u * p)
    )


def ref(T):
    assert 700 <= T <= 800
    return 0.5 * (
        hermite(T, [19645.0, 25118.0, 53.723, 55.731])
        + hermite(T, [21147.0, 26808.0, 55.856, 57.404])
    )


def heat(k, x, t):
    return (
        x * fusion("L", "F", t)
        + (1 - x) * fusion("K", "F", t)
        + parent(r, k, x, t).enthalpy
    )


def purepath(k, T):
    # archived Cp at melting convention
    return (
        (0.5 * (64.183 + 71.965)) * (T - 765.15)
        + parent(r, k, 0.5, T).enthalpy
        - parent(r, k, 0.5, 765.15).enthalpy
    )


def models(T):
    return {
        "ORNL": liquid(T) - liquid(T0),
        "mol": purepath("mol", T),
        "sp": purepath("sp", T),
        "ORNL_K": scale * (0.5839 * (T - T0) - 0.0001028 * (T * T - T0 * T0)),
        "printed": 77.06 * (T - T0),
    }


def run():
    print("ORNL", scale, latent, liquid(T0) - solid(T0), solid(T0), ref(T0))
    rows = []
    for k in ["mol", "sp", "cal"]:
        rt = root(lambda a: [drive(r, s, a[0], a[1], k) for s in [0, 1]], [0.5, T0])
        assert rt.success
        xe, te = rt.x
        hf = heat(k, 0.5, T0)
        rows.append(
            dict(
                model=k,
                Te=te,
                x=xe,
                latent=heat(k, xe, te),
                ORNL=latent,
                off=hf,
                same=hf - latent,
                solid=ref(T0),
                offset=solid(T0) - ref(T0),
            )
        )
    A = pd.DataFrame(rows)
    print(A.round(3).to_string(index=False))
    A.to_csv(OUT / "kf_models.csv", index=False)
    a = []
    for v in data.itertuples():
        T = v.T
        for k, Q in models(T).items():
            D = v.H - ref(T0) - Q
            a.append(
                dict(
                    T=T,
                    H=v.H,
                    sd=v.sd,
                    n=v.n,
                    method=k,
                    q=Q,
                    inc=Q / (T - T0),
                    req=(v.H - ref(T0) - latent) / (T - T0),
                    req_lo=(v.H - v.sd - 24080 - latent) / (T - T0),
                    latent=D,
                    gap=D - latent,
                    bridge=v.H
                    - v.sd
                    - 24080
                    - latent
                    - 1.1 * (liquid(T) - liquid(805.15)),
                    total=v.H - liquid(T),
                    over=v.H - v.sd - liquid(T),
                )
            )
    B = pd.DataFrame(a)
    B.to_csv(OUT / "kf_data.csv", index=False)
    print(
        B.query("method=='ORNL'")[
            ["T", "inc", "req", "req_lo", "gap", "bridge", "total", "over"]
        ]
        .round(2)
        .to_string(index=False)
    )
    rows = []
    pairs = []
    for name, H in B.groupby("method"):
        for b in [0.0, 1.0, 2.0]:
            lo = max(H.gap - b * H.sd)
            hi = min(H.gap + b * H.sd)
            ratios = []
            for v, w in combinations(H.itertuples(), 2):
                q = (w.gap - v.gap) / (w.sd + v.sd)
                ratios.append(abs(q))
                if b == 1:
                    pairs.append(
                        dict(
                            model=name,
                            a=v.T,
                            b=w.T,
                            gap=w.gap - v.gap,
                            width=w.sd + v.sd,
                            ratio=q,
                        )
                    )
            rows.append(
                dict(
                    model=name,
                    width=b,
                    lo=lo,
                    hi=hi,
                    rms=np.sqrt(np.mean(H.gap**2)),
                    worst=max(abs(H.gap)),
                    pass_n=sum(abs(H.gap) <= b * H.sd),
                    scale=max(ratios),
                    shift=lo <= hi,
                    base=np.mean(H.gap),
                    largest_z=max(abs(H.gap) / H.sd),
                )
            )
    C = pd.DataFrame(rows)
    print(C.query("width==1").round(3).to_string(index=False))
    C.to_csv(OUT / "kf_shifts.csv", index=False)
    pd.DataFrame(pairs).to_csv(OUT / "kf_pairs.csv", index=False)
    U = data["T"].iloc[-1]
    v = data.H.iloc[-1] - data.sd.iloc[-1] - 24080 - latent
    print(
        "last",
        v,
        "sensible",
        liquid(U) - liquid(805.15),
        "clear",
        (v - 1.10 * (liquid(U) - liquid(805.15))) / 40.0,
    )


if __name__ == "__main__":
    run()
