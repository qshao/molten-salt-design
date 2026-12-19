"""Two-direction chloride order test. No choice of a fitted curve."""

from context42 import OUT, save, DATA
from basin42 import X, TOP
from itertools import product


def main():
    # ID 164 is lower than two distinct measurements on opposite sides.
    # Upper bound g(x_164) excludes a high liquidus at either adjacent point
    # only conditional on the active branch. Test both branches explicitly.
    rows = []
    for j in [163, 164]:
        q = DATA[j]
        r = q.x[1]
        k = 5 if j == 164 else 8
        p = X[k] / 100
        u = TOP[k] + 273.15
        # If the witness p is assigned Li solid, it must lie to the right
        # of r (larger xK) to force the conflict. For K solid the reverse.
        # Both witnesses lie to the right. Only the Li case forces order.
        assert p > r
        for px, frame, w, err in product(
            [0, 0.5, 1, 2, 3, 4], [0, 1], [0, 2], [0, 0.0005]
        ):
            dx = (px + frame) / 631
            dt = (px + frame) * 500 / 426
            # Worst shift of p toward lower T and of the graph toward higher T.
            # Endpoint variations of frame and marker can be maximized by
            # moving both frame edges the same way.
            gap = u - w - q.t - dt
            direction = 1 if j == 164 else -1
            reversal = direction * (p - r) - dx - err
            slope = max(0, gap - 20) / (-reversal) if reversal < 0 else ""
            rows.append(
                dict(
                    id=j,
                    r=r,
                    t=q.t,
                    k=k,
                    p=p,
                    u=u,
                    marker=px,
                    frame=frame,
                    width=w,
                    rounding=err,
                    dx=dx,
                    dt=dt,
                    temperature_gap=gap,
                    ordered_margin=reversal,
                    order_floor=gap / 2 if reversal >= 0 else "",
                    failure=int(gap >= 20 and reversal >= 0),
                    steepness=slope,
                )
            )
    save(OUT / "chloride_order.csv", rows)
    for q in rows:
        if (
            q["id"] == 164
            and q["frame"] == 0
            and q["rounding"] == 0
            and q["width"] == 2
        ):
            print(q["marker"], q["order_floor"], q["ordered_margin"])


if __name__ == "__main__":
    main()
