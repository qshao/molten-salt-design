"""Sensitivity of mixing weights to externally specified coordination conventions."""

from math import atanh
from references import FLINAK

# Li, Na, K. First row is the inherited proxy from binary mixtures.
# Last two rows are Table 1, https://arxiv.org/pdf/2003.07462#page=5
SOURCES = {
    "binary proxies": FLINAK.descriptors,
    "ternary AIMD": (4.00, 5.42, 7.12),
    "ternary x-ray": (3.3, 3.8, 4.0),
}


def asymmetries(z, eta):
    w = [v**eta for v in z]
    return tuple((w[j] - w[i]) / (w[j] + w[i]) for i, j in ((0, 1), (1, 2), (0, 2)))


if __name__ == "__main__":
    for label, z in SOURCES.items():
        a, b, c = asymmetries(z, FLINAK.exponent)
        print(label, "Li-Na, Na-K, Li-K", *(round(v, 6) for v in (a, b, c)))
        assert abs(atanh(a) + atanh(b) - atanh(c)) < 1e-12
