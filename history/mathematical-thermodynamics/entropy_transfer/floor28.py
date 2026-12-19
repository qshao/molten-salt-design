"""Continuous heat capacity and field-correction bounds on all LNKC compositions."""

from base28 import save, R
from base27 import CENTRAL, PARAMS
from cage_bound import check, prob, ZERO, ONE
from certify import ivm, pieces, scalar, sqrt, mag
from envelope import response
from field_bound import paths
from path28 import ht, FLINAK


def main():
    tmin = ivm(550)
    w = [sqrt(scalar(v)) for v in ht.RAD]
    r = w[0] / (w[0] + w[2])
    p0 = min((3 - 2 * (prob(r, n) + prob(1 - r, n))).a for n in range(6, 14))
    scale = 2 * (1 / w[0] + 1 / w[2]) * w[4]
    assert min(ht.PURE) > 64 and p0 > ivm("2.613") and scale < ivm("4.63")
    v1 = v2 = ZERO
    for t in pieces(tmin, ivm(1360), 512):
        weights = paths(t)
        v1 = max(v1, (sum(mag(z[1]) for z in weights) / 2).b)
        v2 = max(v2, (sum(mag(z[2]) for z in weights) / 2).b)
    # P in [3-4(5/6)^5,3]. Reference P* in [p0,3].
    var = 4 * (1 - ONE / 6) ** 5
    c = (var + 3 / p0 * (3 - p0)) / p0
    d = c * v1
    dd = c * v2 + 2 * d * (3 - p0) * v1 / p0
    negative = sum(
        max(ZERO, ((scalar(a) ** 2 - scalar(b) ** 2) / (12 * tmin**2)).b)
        for a, b in FLINAK.pairs[1].modes
    )
    from junctions28 import energy

    assert energy(4, "legacy")[1] < 3.31 and energy(4, "legacy")[2] == 1
    # P_LC<=.25*(11050+7450+5525/4)/4039.0625 < 1.24.
    assert PARAMS[1].max() < 105 and PARAMS[1].min() > 0 and PARAMS[2].min() > 980
    rows = []
    for limit in [58, 105]:
        cp = 64 - scalar(R) * (
            negative * (scale / 4 + ivm("1.24") * ivm("3.31"))
            + scale / 4 * limit * (d + dd) / tmin
        )
        assert cp > 30
        rows.append(
            [
                limit,
                *[float(x) for x in [p0, scale.b, v1, v2, d.b, dd.b, negative.b, cp.a]],
            ]
        )
    save("positive", "h_u p0 scale tv1 tv2 dr ddr band cp_min", rows)
    assert CENTRAL[1] < 58 and CENTRAL[2] > 980
    response()
    mult = scale * 58 / p0
    scales = [(mult / tmin, mult / 764, ZERO)]
    result = []
    for n in range(6, 14):
        cells, u, v = check(
            ZERO, ZERO, ONE, n, r, scales, (1, ivm(".227"), ivm(".146"))
        )
        result.append([n, cells, float(u), float(v)])
    save("path_loss", "n cells cost anchor", result)


if __name__ == "__main__":
    main()
