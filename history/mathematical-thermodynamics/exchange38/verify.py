"""Check Gibbs derivatives independently and check the reported data splits."""

import numpy as np
from core import OUT, read, correction, SYS
from basis import OPS
from route import selected
from fourth import motif


def run():
    rng = np.random.default_rng(38)
    h = 1e-5
    checks = []

    def test(fn, x):
        mu, f, H = fn(x)
        np.testing.assert_allclose(x @ mu, f, atol=1e-13)

        def G(y):
            return y.sum() * fn(y / y.sum())[1]

        numerical = np.array(
            [(G(x + h * d) - G(x - h * d)) / (2 * h) for d in np.eye(len(x))]
        )
        d = rng.normal(size=len(x))
        d -= d.mean()
        d /= np.linalg.norm(d)
        dp = (fn(x + h * d)[0] - fn(x - h * d)[0]) / (2 * h)
        checks.append((max(abs(mu - numerical)), abs(d @ dp - d @ H @ d), abs(x @ dp)))

    for _ in range(4):
        x = rng.dirichlet([3] * 3)
        for code in OPS:
            test(lambda y: correction("LNK", "F", y, {("LNK", "F"): code}), x)
        x = rng.dirichlet([3] * 4)
        for args in [(1, 0, 0), (4 / 3, 2, 1), (0.5, 3, 6)]:
            test(lambda y: motif(y, *args), x)
    for x in [np.eye(4)[0], np.array([0.0, 0.2, 0.4, 0.4])]:
        for power in [0, 1, 2, 6]:
            mu, f, H = motif(x, 1, 0, power)
            assert f == 0 and not mu[x > 0].any() and np.isfinite(H).all()
    ops = selected()["bridge"][1]
    for s, a in SYS:
        x = rng.dirichlet([3] * len(s))
        test(lambda y: correction(s, a, y, ops), x)
        mu, f, H = correction(s, a, x, ops)
        v, g, J = correction(s[::-1], a, x[::-1], ops)
        np.testing.assert_allclose(mu, v[::-1], atol=1e-14)
        np.testing.assert_allclose(f, g, atol=1e-14)
        np.testing.assert_allclose(H, J[::-1, ::-1], atol=1e-14)
        for n in range(1, len(s)):
            y = x[:n] / x[:n].sum()
            m1, g1, _ = correction(s[:n], a, y, ops)
            m2, g2, _ = correction(s, a, np.pad(y, (0, len(s) - n)), ops)
            np.testing.assert_allclose(m1, m2[:n], atol=1e-13)
            np.testing.assert_allclose(g1, g2, atol=1e-13)
            if n < 3:
                assert g1 == 0 and not m1.any()
    print(len(checks), "derivative checks, peak discrepancies", np.max(checks, axis=0))
    assert np.max(checks) < 1e-7
    screen = read(OUT / "screen.csv")
    assert len(screen) == 200 and sum(int(r["positive"]) for r in screen) == 164
    assert min(float(r["low"]) for r in read(OUT / "averaged_guard.csv")) > 0
    controls = read(OUT / "fourth.csv")
    passes = [
        r
        for r in controls
        if abs(float(r["pressure_widths"])) <= 1
        and all(abs(float(r[k])) < 10 for k in ["INL", "heating", "cooling"])
    ]
    assert len(controls) == 190 and len(passes) == 19
    assert all(float(r["change"]) < 0 and float(r["Cl"]) < -34.69 for r in passes)
    assert all(int(r["excluded"]) for r in read(OUT / "convex_exclusion.csv"))
    print("All checks passed")


if __name__ == "__main__":
    run()
