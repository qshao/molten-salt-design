"""Optional check of Lipkina et al., Fig. 6. Pass the published JPEG as the argument.
https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg
"""

from hashlib import sha256
import sys
from pathlib import Path
from scipy.optimize import least_squares
import numpy as np
from PIL import Image

imagefile = (
    Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("l6.jpg")
)
assert (
    sha256(imagefile.read_bytes()).hexdigest()
    == "d6839cf890c6796f8e0331689f13b08ed929d28edc67c5768286c834de87900c"
)
im = np.array(Image.open(imagefile).convert("L"))


def temp(v):
    return 1300 - (float(v) - 19.5) * 500 / 1302


def fit(x, y, square=False):
    v, u = np.where(im[y - 21 : y + 21, x - 21 : x + 21] < 128)
    u += x - 21
    v += y - 21

    def loss(z):
        a, b, r = z
        radii = (
            np.maximum(np.abs(u - a), np.abs(v - b))
            if square
            else np.hypot(u - a, v - b)
        )
        return radii - r

    a, b, r = least_squares(loss, [x, y, 14 if square else 15.5], loss="soft_l1").x
    print("center", a, b, "radius", r, "xNaF", (2101.5 - a) / 1865, "T", temp(b))
    return temp(b)


t57 = fit(1355, 704)
t69 = fit(1356, 827, True)

np.testing.assert_allclose(
    [t57, t69], [1036.76496294748, 990.20174325004], rtol=0, atol=1e-5
)
