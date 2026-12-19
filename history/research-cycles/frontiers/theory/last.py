"""Exclude a terminal transition in the same 10c window using only marker 756."""

import pandas as pd
from stress import bounds, raw
from section import window
from cotectic import heats
from interval import I, IR, N, OUT, plus, minus, times, dec, dot, diff, log, down, up
from base import vertices


def run():
    n = I(".42")
    z, v, t = window(0.005, 2, 2)
    # For a marker inside both axes, extrema are obtained by moving the
    # frame endpoints together, opposite to the center shift.
    n2 = (I("984") - I("764.5") + I([-4, 4])) / I("478.5")
    v2 = I([".65245", ".65255"])
    v2 = v2 / (1 + v2)
    t2 = 1300 - (I("294.5") - 66 + I([-4, 4])) * 500 / 415
    assert t2 - 10 > 1009
    x = [n, (1 - n) * v, (1 - n) * (1 - v)]
    y = [n2, (1 - n2) * v2, (1 - n2) * (1 - v2)]
    xx = [[n, (1 - n) * k, (1 - n) * (1 - k)] for k in [v.a, v.b]]
    yy = [
        [a, (1 - a) * k, (1 - a) * (1 - k)] for k in [v2.a, v2.b] for a in [n2.a, n2.b]
    ]
    ell = [log(b / a) for b, a in zip(y, x)]
    b = bounds(xx, yy)
    U = "937.671568627451"
    rows = []
    gain = plus(times(I(".3"), ell), times(I("1.3"), b))
    for model, target, B in [("study38", 957, 0), ("heat", 930, 4500)]:
        if model == "study38":
            q = plus(raw(x, str(target), U), raw(y, U, "1009"))
        else:
            q = minus(diff(N, I(target)), diff(N, I(1009)))
        for key, w, H in vertices(N):
            w = list(map(dec, w))
            loss = (
                dot(w, minus(q, gain))
                - (dec(H) + B) * (1 / I(target) - 1 / I(1009)) / IR
            )
            # Check monotone thermal signs separately on both rectangles.
            if model == "study38":
                lower = min(
                    down(dot(w, heats(feed, 830, 1050)) - dec(H)) for feed in (x, y)
                )
            else:
                from interval import standards

                fusion = [
                    a - c * 830**2 - e * 830 + 2 * f / 830
                    for _, a, b0, c, e, f in standards(N)
                ]
                lower = down(dot(w, fusion) - dec(H) - B)
            assert loss > 0 and lower > 0
            rows.append(
                dict(
                    model=model,
                    T=target,
                    B=B,
                    key=key,
                    margin=down(loss),
                    min_transfer=lower,
                    lower_756=down(t2 - 10),
                    upper_middle=up(t + 10),
                )
            )
    f = pd.DataFrame(rows)
    print(f.to_string(index=False))
    f.to_csv(OUT / "last.csv", index=False)


if __name__ == "__main__":
    run()
