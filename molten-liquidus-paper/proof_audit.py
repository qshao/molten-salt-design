"""Independent finite checks and explicit C2 realizations of Eq. 8a."""

from itertools import product, combinations_with_replacement
from math import log
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
from analysis import l, LIQUIDS, OUT, R
from bounds import minimum, window
from stability import capacity, criterion


def exhaustive():
    # The infimum of the reachable interval is propagated using only
    # integer arithmetic. After a strict descent constraint the inherited
    # lower end is open, even when the preceding minimum was attained.
    options = list(combinations_with_replacement(range(-2, 3), 2))
    counts = dict(total=0, feasible=0, equality=0, changed=0, nonlocal_failure=0)
    for n in range(1, 4):
        for inside in product(options, repeat=n):
            intervals = ((0, 0),) + inside + ((0, 0),)
            a, b = zip(*intervals)
            # Independent minimum total variation via shortest paths on integer
            # nodes. For integer endpoints the forward projection is integral.
            costs = {0: 0}
            p = [0]
            for lo, hi in intervals[1:]:
                costs = {
                    t: min(v + abs(t - u) for u, v in costs.items())
                    for t in range(lo, hi + 1)
                }
                p.append(max(lo, min(hi, p[-1])))
            for caps in product((1, 2), repeat=n + 1):
                counts["total"] += 1
                D = 2 * sum(caps)
                smallest = 0
                feasible = True
                for (lo, hi), drop in zip(intervals[1:], caps):
                    inherited = smallest - drop
                    if inherited >= hi:
                        feasible = False
                        break
                    smallest = max(lo, inherited)
                K = np.r_[0, np.cumsum(caps)]
                margin, _, _, v = criterion(a, b, K)
                assert feasible == (v is not None)
                if margin == 0:
                    counts["equality"] += 1
                if not feasible:
                    if all(a[j] - b[j + 1] < d for j, d in enumerate(caps)):
                        counts["nonlocal_failure"] += 1
                    continue
                counts["feasible"] += 1
                # A positive integer pair margin is at least one, so a
                # reduction by the fraction 1/D preserves every inequality.
                z = [D * t for t in p]
                for j in reversed(range(len(caps))):
                    z[j] = min(z[j], z[j + 1] + (D - 1) * caps[j])
                assert all(lo * D <= t <= hi * D for (lo, hi), t in zip(intervals, z))
                assert all(z[j] - z[j + 1] < D * d for j, d in enumerate(caps))
                assert sum(abs(r - t) for r, t in zip(z, z[1:])) == D * costs[0]
                assert abs(sum(abs(np.diff(v))) - costs[0]) < 1.0e-11
                if any(t != D * u for t, u in zip(z, p)):
                    counts["changed"] += 1
    assert tuple(counts.values()) == (55860, 30996, 16326, 7532, 640)
    print("Exact discrete checks", counts)
    # Near equality on a binary-exact grid and a nonadjacent failure.
    for delta in [-(2.0**-32), 0.0, 2.0**-32]:
        a = [0, 1 + delta, 0]
        assert (criterion(a, a, [0, 1, 2])[3] is not None) == (delta < 0)
    assert criterion([0, 2, -1, 0], [0, 2, 2, 0], [0, 1, 2, 3])[3] is None
    return counts


def endpoints():
    for key in ["NR-F", "NC-F"]:
        p = LIQUIDS[key]
        for i in (0, 1):
            t = l.liquidus(key, 1 - i)
            d = pd.DataFrame(
                dict(
                    id=["e", "A", "B"],
                    x=[p["x_e"], 1 - i, 1 - i],
                    observed=[p["T_e"], t, t],
                )
            )
            M, r = minimum(key, i, d, 0.0)
            assert len(r) == 2 and M == 0 and r[-1]["y"] == 1
            for j in (0, 1, 2):
                bad = d.copy()
                bad.loc[j, "observed"] += 2
                assert minimum(key, i, bad, 1.0) == (None, [])
            mid = (p["x_e"] + 1 - i) / 2
            d.loc[1:, "x"] = mid
            d.loc[1:, "observed"] = [t - 50, t - 53]
            assert minimum(key, i, d, 1.0) == (None, [])
            assert len(minimum(key, i, d, 2.0)[1]) == 3


def realization(k, frame, tol, i, case):
    # Construct a single corrected liquid. For y on the branch, K'(ln y)
    # equals the pointwise lower envelope, evaluated from reference jets.
    p = LIQUIDS[k]
    salt = p["salts"][i]
    M, nodes = minimum(k, i, frame, tol)
    y, a, b = [np.array([row[t] for row in nodes]) for t in ("y", "lo", "hi")]
    integral, base, heat = capacity(k, i, True)
    K = np.r_[0.0, np.cumsum([integral(left, right) for left, right in zip(y, y[1:])])]
    gap, j, h, v = criterion(a, b, K)
    assert v is not None
    ratio = min(
        (K[n] - K[m] + b[n] - a[m]) / (K[n] - K[m])
        for n in range(1, len(K))
        for m in range(n)
    )
    eps = min(1.0, ratio) / 2
    d = eps / 4
    factor = eps / (2 - eps)
    assert min(np.diff(v) / np.diff(K)) / (1 - 2 * d) >= factor - 1 - 1.0e-10
    # At each segment integrate dq/dln y independently in physical
    # coordinates, reconstruct the competing partial from Gibbs-Duhem.
    companion = [0.0]
    records = []
    for n, (left, right) in enumerate(zip(y, y[1:])):
        dv = v[n + 1] - v[n]
        span = K[n + 1] - K[n]
        if dv == 0:
            companion.append(companion[-1])
            continue

        def coordinate(u):
            return integral(left, u) / span

        points = [
            brentq(lambda u: coordinate(u) - t, left, right, xtol=1.0e-15)
            for t in (d / 2, 1.5 * d, 1 - 1.5 * d, 1 - d / 2)
        ]

        def dq(u):
            t = coordinate(u)
            w = max(0.0, min(1.0, t / d - 0.5, (1.0 - t) / d - 0.5))
            x = 1 - u if i else u
            H, S = l.reference(p, l.Jet(x, 1))
            g = min(1 + x * (1 - x) * (H.h / T - S.h) / R for T in (600.0, 1300.0))
            slope = dv * w * g / (span * (1 - 2 * d))
            assert g + slope >= factor * g - 1.0e-10
            return slope / u

        # Splits include all taper boundaries. Changes of temperature endpoint
        # in the envelope are handled by adaptive quadrature.
        q = quad(dq, left, right, points=points, epsabs=1.0e-10, epsrel=1.0e-10)[0]
        assert abs(q - dv) < 1.0e-9
        other = quad(
            lambda t: -t * dq(t) / (1 - t),
            left,
            right,
            points=points,
            epsabs=1.0e-10,
            epsrel=1.0e-10,
        )[0]
        companion.append(companion[-1] + other)
    for n, row in enumerate(nodes[1:-1], 1):
        x = 1 - y[n] if i else y[n]
        t = brentq(lambda T: window(k, i, x, T) - v[n], p["T_e"], l.liquidus(k, 1 - i))
        other = companion[n] - window(k, 1 - i, x, t)
        assert other < 0
        for ident in row["id"].split("+"):
            obs = frame.loc[frame.id == ident, "observed"].item()
            assert abs(t - obs) <= tol + 1.0e-8
            records.append(
                dict(
                    case=case,
                    id=ident,
                    salt=salt,
                    x=x,
                    T=t,
                    observed=obs,
                    error=t - obs,
                    q_i=v[n],
                    q_other=companion[n],
                    other_D_over_RT=other,
                )
            )
    summary = dict(
        case=case,
        salt=salt,
        tol=tol,
        margin=gap,
        epsilon=eps,
        gamma_lower=base * factor,
        M=M,
        heat_min=heat,
        n=len(records),
        worst=max(abs(r["error"]) for r in records),
        max_competing=max(r["other_D_over_RT"] for r in records),
    )
    if case == "expanded" and i == 0:
        X = np.polynomial.Polynomial([0, 1])
        H = (
            np.polynomial.Polynomial(p["H"])
            + p["strain"] * X * (1 - X) * (X - p["x_e"]) ** 2
        )
        assert H.deriv(2)(y[j]) < 0 and not any(
            y[j] <= r <= y[h] for r in H.deriv(2).roots() if np.isreal(r)
        )
        assert (nodes[j]["id"], nodes[h]["id"]) == ("S07", "68")
        # On this short interval H''<0, so the lower envelope occurs
        # at 600 K. Integrate directly as a reference activity difference.
        ref = lambda u: window(k, i, u, 600.0)
        delta = ref(y[j]) - ref(y[h])
        assert abs(delta - (K[h] - K[j])) < 1.0e-10
        bound = gap / log(y[h] / y[j])
        print("Upper bound on mean Gamma at 600 K for S07 to 68", bound)
        assert 0.00437 < bound < 0.00438
    return summary, records


def high_precision():
    """Recompute the limiting pair directly, without the quadrature or LP code."""
    import json
    import mpmath as mp
    from analysis import D

    with mp.workdps(60):
        raw = json.loads(
            (D / "calculator" / "constants.json").read_text(), parse_float=mp.mpf
        )
        p = raw["liquids"]["NC-F"]
        assert p["S"] == [0.0]
        obs = pd.read_csv(OUT / "ledger.csv", dtype=str).set_index("id")
        a, b, c, e, g = raw["fusion"]["NaF"]

        def H(x):
            return (
                mp.polyval(p["H"][::-1], x)
                + p["strain"] * x * (1 - x) * (x - p["x_e"]) ** 2
            )

        def L(x, t):
            fus = a + b * t + c * t * t + e * t * mp.log(t) + g / t
            return -mp.log(x) - (fus + H(x) + (1 - x) * mp.diff(H, x)) / (raw["R"] * t)

        (x1, t1), (x2, t2) = [
            tuple(mp.mpf(obs.loc[j, k]) for k in ("x", "observed"))
            for j in ("S07", "68")
        ]
        # H'' is convex quadratic and negative at both ends. Thus 600 K
        # minimizes the factor throughout, and the integral is an activity difference.
        assert p["strain"] > 0 and max(mp.diff(H, x, 2) for x in (x1, x2)) < 0

        def margin(tol):
            return L(x1, 600) - L(x2, 600) - L(x1, t1 - tol) + L(x2, t2 + tol)

        lo, hi = mp.mpf("28.37"), mp.mpf("28.38")
        root = mp.findroot(margin, (lo, hi))
        assert margin(lo) < 0 < margin(hi) and abs(margin(root)) < mp.mpf("1e-50")
        print("High precision root", mp.nstr(root, 40))
        assert abs(root - mp.mpf("28.37641846038")) < mp.mpf("1e-12")
        result = dict(
            infimum=root,
            margin_28_37=margin(lo),
            margin_28_38=margin(hi),
            upper_mean=margin(hi) / mp.log(x2 / x1),
        )
        assert result["upper_mean"] < mp.mpf("0.004372")
        pd.DataFrame([{k: mp.nstr(v, 20) for k, v in result.items()}]).to_csv(
            OUT / "proof_pair.csv", index=False
        )


if __name__ == "__main__":
    high_precision()
    endpoints()
    counts = exhaustive()
    ledger = pd.read_csv(OUT / "ledger.csv", dtype={"id": str})
    summaries = []
    records = []
    for case, k, tol in [
        ("RbF", "NR-F", 24),
        ("CsF", "NC-F", 24),
        ("expanded", "NC-F", 28.38),
    ]:
        frame = ledger[
            (ledger.system == k)
            & ledger.role.isin(
                ["primary", "additional"] if case == "expanded" else ["primary"]
            )
        ].copy()
        frame.loc[frame.id.isin(["57", "69"]), "x"] = 0.4
        for i in (0, 1):
            summary, points = realization(k, frame, tol, i, case)
            summaries.append(summary)
            records.extend(points)
        assert {r["id"] for r in records if r["case"] == case} == set(frame.id)
    pd.DataFrame([counts]).to_csv(OUT / "proof_discrete.csv", index=False)
    pd.DataFrame(summaries).to_csv(OUT / "proof_summary.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / "proof_states.csv", index=False)
