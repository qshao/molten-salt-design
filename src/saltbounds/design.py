"""Classify fixed designs directly from positive and negative certificates."""

from itertools import combinations
from fractions import Fraction as F
from .certificates import certify
from .data import require, observations, load_json
from .witness import pair, check_liquid


def score_predictions(points, proofs, dx=0, B=0, U=800, L=24):
    ids = frozenset(proofs[0]["train"])
    require(
        sorted(points.keys() - ids) == sorted(z["key"] for z in proofs),
        "incomplete target set",
    )
    training = {i: points[i] for i in ids}
    bounds = {
        c["key"]: certify(c, training, points[c["key"]][0], dx=dx, B=B, U=U, L=L)
        for c in proofs
    }
    return ids, bounds


def survivors(ids, omitted, n):
    return {
        frozenset(c) for c in combinations(ids, n) if all(set(c) & o for o in omitted)
    }


def confirm_designs(folder):
    points = observations()
    primary = load_json(folder / "design_lower24.json")
    other = load_json(folder / "design_other.json")
    require(
        (len(primary), len(other["pairs"])) == (29, 8), "incomplete witness collection"
    )
    forbidden = [pair(z, points)[0] for z in primary + other["pairs"]]
    remaining = [survivors(points, forbidden, n) for n in range(8)]
    require(not any(remaining[:-1]), "smaller design unresolved")
    approved = {}
    for proofs in other["upper"]:
        ids, bounds = score_predictions(points, proofs)
        require(len(ids) == 7 and ids not in approved, "duplicate or wrong input count")
        require(all(b.radius < 10 for b in bounds.values()), "insufficient guarantee")
        approved[ids] = bounds
    require(
        set(approved) == remaining[-1] and len(approved) == 6, "unresolved subset(s)"
    )
    selected = min(
        approved, key=lambda ids: max(b.radius for b in approved[ids].values())
    )
    # Check existence for the full table, and a separate single liquid near all decisions.
    check_liquid(load_json(folder / "basinproof.json")["solution"], points, F("15.753"))
    curve = load_json(folder / "decision_curve.json")
    g = check_liquid(curve, {i: points[i] for i in selected}, 24)
    for k, p in approved[selected].items():
        x = points[k][0]
        t = curve["forecast"][k]
        eps = F(".00001")
        require(g(x, t - eps) > 0 and g(x, t + eps) < 0, "curve root")
        require(abs(t - p.center) + eps < F(".0501"), "curve far from midpoint")
    return selected, approved


def confirm_assay(folder, approved):
    points = observations()
    defeated = set()
    for r in load_json(folder / "assay_pairs.json"):
        require(r["dx"] == F(".0005"), "assay mismatch")
        omitted, _ = pair(r, points, r["dx"])
        defeated.add(frozenset(points.keys() - omitted))
    require(defeated == set(approved), "missing assay counterexample")
    results = []
    for name, n, dx in [
        ("assay", 7, F(".0004")),
        ("assay_eight", 8, F(".0005")),
        ("assay_eight", 8, F(".001")),
    ]:
        options = []
        for rec, proofs in load_json(folder / (name + ".json")):
            if rec["delta"] != dx:
                continue
            ids, bounds = score_predictions(points, proofs, dx)
            require(len(ids) == n, "wrong design size")
            options.append((max(p.radius for p in bounds.values()), sorted(ids)))
        radius, ids = min(options)
        require(radius < 10, "no guaranteed solution")
        results.append((dx, ids, radius))
    return results
