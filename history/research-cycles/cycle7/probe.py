"""Where does the two-node projection lose the assessed partial potential?"""

from curvature import Curve, DATA, IDS, OUT, PAIRS, binary, np, ps, quad, save, term


def regions():
    rows = []
    for s, a in PAIRS:
        for i in IDS:
            q = DATA[i]
            if (s, a) != (q.s, q.a):
                continue
            t = q.t
            x = np.array(q.x)
            u = x[0]
            m = Curve((s, a), "SL")
            delta = (m.state(s, a, x, t) - ps.controls()["SP"].state(s, a, x, t)).mu(x)
            total = np.zeros(2)
            parts = []
            for l, h in [(0, 1 / 3), (1 / 3, 2 / 3), (2 / 3, 1)]:
                out = np.zeros(2)
                for left, right in [(l, min(u, h)), (max(l, u), h)]:
                    if right <= left:
                        continue
                    z, w = quad(24)
                    for p, b in zip(left + (right - left) * z, w * (right - left)):
                        y = np.array([p, 1 - p])
                        v = np.array([1.0, -1])
                        L = term(y, 0, 1, *binary(s, a, p, t, "SL"))
                        D = (L - ps.controls()["SP"].state(s, a, y, t)).h
                        if p > u:
                            out[0] -= b * (1 - p) * (v @ D @ v)
                        else:
                            out[1] -= b * p * (v @ D @ v)
                parts.append(out)
                total += out
            assert max(abs(delta - total)) < 1e-5
            for j in range(2):
                rows.append(
                    dict(
                        id=i,
                        system=s + "-" + a,
                        ion=s[j],
                        total=delta[j],
                        low=parts[0][j],
                        mid=parts[1][j],
                        high=parts[2][j],
                    )
                )
    save(OUT / "regions.csv", rows)


if __name__ == "__main__":
    regions()
