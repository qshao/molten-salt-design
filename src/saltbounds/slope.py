"""Paired Gibbs energies under successively stronger equalities at the omitted feed."""

from scipy.optimize import linprog
from scipy.sparse import block_diag, csr_matrix, hstack, vstack, diags, eye
import numpy as np
from scipy.optimize import brentq
from saltbounds.data import observations
from saltbounds.properties import Family, field
from saltbounds.scenarios import Example, gas
from saltbounds.decisions import interval
from saltbounds.thermo import J, R, D


def describe(v, family):
    train = family.points
    e = Example(family, v)
    check = e.check(train)
    x = 0.4
    t = e.liquidus(x)
    h, s = e.properties(x)
    a = e.activity(x, 0, 830)
    mu = gas * 830 * e.drive(x, 830)[0]
    xl = brentq(lambda z: e.drive(z, 830)[0], x, 0.55) if t > 830 else x
    assert max(check["early_max"], check["final_max"]) < float(family.temperature_width)
    assert e.drive(x, 830)[1] < 0 and e.drive(xl, 830)[1] < 0
    if t > 830:
        assert abs(e.drive(xl, 830)[0]) < 1e-9 and mu > 0
    else:
        assert mu < 0
    return dict(
        T=t,
        H582=check["H582"],
        H400=h @ [0.6, 0.4],
        S400=s @ [0.6, 0.4],
        K_partialH=h[0],
        K_partialS=s[0],
        K_activity=a,
        K_drive_Jmol=mu,
        solid_pct=100 * (1 - x / xl),
        max_early=check["early_max"],
        max_final=check["final_max"],
        T_E=check["te"],
    )


def _minimum_variation(threshold, c, A_ub, b_ub, A_eq, b_eq, bounds, method, options):
    """Penalize jumps in both entropy curvature slopes and the common heat slope."""
    # Unknowns contain f0, f''', h0, h''', pure shifts, twice, then min driving force in RT units.
    m = (len(c) - 5) // 4

    def third_diff(start):
        return hstack(
            [
                csr_matrix((m - 2, start)),
                diags([-1.0, 1.0], [0, 1], shape=(m - 2, m - 1)),
                csr_matrix((m - 2, len(c) - start - m + 1)),
            ]
        )

    V = vstack([third_diff(1), third_diff(m + 1), third_diff(2 * m + 3)])
    n = V.shape[0]
    inequalities = vstack(
        [
            hstack([A_ub, csr_matrix((A_ub.shape[0], n))]),
            hstack([V, -eye(n)]),
            hstack([-V, -eye(n)]),
        ]
    )
    limits = list(bounds)
    limits[-1] = (threshold / (830 * float(R)), None)
    res = linprog(
        np.r_[np.zeros(len(c)), np.ones(n)],
        A_ub=inequalities,
        b_ub=np.r_[b_ub, np.zeros(2 * n)],
        A_eq=hstack([A_eq, csr_matrix((A_eq.shape[0], n))]),
        b_eq=b_eq,
        bounds=limits + [(0, None)] * n,
        method=method,
        options=options,
    )
    if res.success:
        res.x = res.x[: len(c)]
    return res


def shared_heat(
    shrink=1,
    mesh=200,
    first=None,
    local=True,
    *,
    shift=False,
    temperature_width=None,
    probe=".5824",
    common_shifts=(-0.13, -0.19),
    minimum_drive=None,
):
    """Equal heat functions. Optionally match entropy and curvature at x = 0.4."""
    train = {k: q for k, q in observations().items() if k != "B11"}
    width = 2 * D(shrink) if temperature_width is None else D(temperature_width)
    f = Family(
        "shared",
        mesh=mesh,
        train=train,
        onset=interval(train, width),
        probe=probe,
        shift=shift,
        temperature_width=width,
        scale_width=shrink,
        first_x=first,
    )
    objective = f.activity(0.4, 0, 830)
    options = f.constraints(stable=True)
    A = options["A_ub"]
    upper = options["b_ub"]
    limits = options["bounds"]
    if common_shifts is not None:
        assert len(common_shifts) == 2 and max(map(abs, common_shifts)) <= shrink
        limits[-2:] = [(z, z) for z in common_shifts]
    # Variables are [f1'',h1'',u1,v1,f2'',h2'',u2,v2] in library slope convention.
    n = f.size
    eq = csr_matrix(np.hstack([np.eye(n)[f.m : -2], -np.eye(n)[f.m : -2]]))
    krow = np.zeros(n)
    krow[0] = 1
    krow[1 : f.m] = np.diff(np.minimum(np.array(f.grid, float), 0.4))
    if local:
        eq = vstack((eq, csr_matrix(np.r_[krow, -krow])))

    srow = f.vector(field(0, ".4", 0).times(0.6) + field(0, ".4", 1).times(0.4))
    if local:
        eq = vstack((eq, csr_matrix(np.r_[srow, -srow])))
    c = f.vector(objective)
    # Maximize the smaller of the two distances to saturation at 830 K.
    standard = float(f.dr(".4", 0, 830).const.mid)
    rows = vstack(
        [
            hstack([block_diag((csr_matrix(A), A)), csr_matrix((2 * len(upper), 1))]),
            csr_matrix([np.r_[c, np.zeros(n), 1], np.r_[np.zeros(n), -c, 1]]),
        ]
    )
    if common_shifts is None:
        refs = np.eye(n)[-2:]
        eq = vstack([eq, csr_matrix(np.c_[refs, -refs])])
    args = dict(
        c=np.r_[np.zeros(2 * n), -1],
        A_ub=rows,
        b_ub=np.r_[np.tile(upper, 2), -standard, standard],
        A_eq=hstack([eq, csr_matrix((eq.shape[0], 1))]),
        b_eq=np.zeros(eq.shape[0]),
        bounds=limits * 2 + [(None, None)],
        method="highs",
        options=options["options"],
    )
    res = (
        linprog(**args)
        if minimum_drive is None
        else _minimum_variation(minimum_drive, **args)
    )
    assert res.success, res.message
    pair = res.x[:-1].reshape(2, n)
    np.testing.assert_allclose(pair[0, f.m :], pair[1, f.m :], rtol=0, atol=1e-8)
    pair[1, f.m :] = pair[0, f.m :]
    assert np.array_equal(pair[0, f.m :], pair[1, f.m :])
    samples = []
    assert res.x[-1] > 0
    for name, v in zip(("low", "high"), pair):
        check = Example(f, v).check(train)
        assert max(check["early_max"], check["final_max"]) < float(width)
        row = describe(v, f)
        if minimum_drive is not None:
            assert abs(row["K_drive_Jmol"]) >= minimum_drive - 1e-6

        gamma = 1 + 0.24 * (krow @ v + 1000 / 830 * (krow[: f.m] @ v[f.m : 2 * f.m]))
        row["Gamma"] = gamma
        row["Gex400"] = row["H400"] - 830 * row["S400"]
        row["Gex_slope"] = (
            row["Gex400"] - row["K_partialH"] + 830 * row["K_partialS"]
        ) / 0.4
        samples.append(
            dict(
                kind="fixed local" if local else "common heat",
                first=first or "250/999",
                mesh=mesh,
                scale=shrink,
                branch=name,
                **row,
            )
        )

    low, high = samples[-2:]
    if local:
        assert abs(low["Gex400"] - high["Gex400"]) < 1e-7
        assert abs(low["Gamma"] - high["Gamma"]) < 1e-9
    assert low["T"] < 830 < high["T"] and high["solid_pct"] > 0
    assert (
        abs(
            high["K_drive_Jmol"]
            - low["K_drive_Jmol"]
            + 830 * (high["K_partialS"] - low["K_partialS"])
        )
        < 1e-7
    )

    return samples, dict(
        mesh=mesh,
        scale=shrink,
        first=first,
        local=local,
        grid=list(map(str, f.grid)),
        pair=pair.tolist(),
    )


def local_bounds(count, mesh):
    """Enclose the thermodynamic factor and KCl saturation drive on the same family."""
    if count not in (13, 14):
        raise ValueError("use 13 or 14 compositions")
    rows = []
    train = {k: v for k, v in observations().items() if count == 14 or k != "B11"}
    f = Family("shared", mesh=mesh, train=train)
    f.constrain_invariant(".5822", ".5832", interval(train)[1])
    for x, T in [(D(".4"), 830), (D(".582"), 900)]:
        d = D(".0002")

        def derivative(z):
            return f.activity(z, 1, T) + f.activity(z, 0, T).times(-1)

        mean = (derivative(x + d) + derivative(x - d).times(-1)).times(
            x * (1 - x) / (2 * d)
        )
        lo, hi = f.bounds(mean)
        rem = J(
            x
            * (1 - x)
            * d
            / 2
            * (12 * (1 + 1000 / D(T)) + max((x - d) ** (-2), (1 - x - d) ** (-2)))
        )
        a, b = f.bounds(f.dr(x, 0, T).times(R * T))
        rows.append(
            dict(
                count=count,
                mesh=mesh,
                x=float(x),
                T=T,
                Gamma_lo=float((lo - rem).mid),
                Gamma_hi=float((hi + rem).mid),
                remainder=float(rem.mid),
                drive_lo=float(a.mid),
                drive_hi=float(b.mid),
            )
        )
    return rows
