"""Manual readings. Pixel convention: x right, y down from crop origin.
Use pdftoppm -f PAGE -l PAGE -scale-to SIZE -x X -y Y -W W -H H -png -singlefile.
Sangster and Pelton, Fig. 2. Aukrust et al. Upper liquidus only.
"""

import numpy as np

# Fig. 2, crop 8 4480 500 3100 1300 950.
kf = [
    [171, 212],
    [267, 283],
    [334, 350],
    [503, 517],
    [539, 582],
    [851, 528],
    [975, 385],
    [1057, 304.5],
    [1123.5, 249.5],
    [1182, 209.5],
]
# y position of ticks on each axis, linearly interpolate across scan.
yticks = {
    2: (
        [450, 550, 650, 750, 850],
        [868, 690, 512, 335, 159.5],
        [866, 689, 511, 333, 157.5],
    )
}


def phase(j):
    assert j == 2
    a, b = np.array(kf).T
    w = (a - (68 + 2 * b / 870)) / (1178 + 2 * b / 870)
    ticks, left, right = map(np.array, yticks[j])
    C = np.array(
        [np.interp(-v, -((1 - u) * left + u * right), ticks) for u, v in zip(w, b)]
    )
    return w, C + 273.15
