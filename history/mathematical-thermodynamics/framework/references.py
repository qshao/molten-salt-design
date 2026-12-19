"""Exact change of reference for the earlier two-state FLiNaK example. No optimization."""

from math import atanh, log
from liquid import Liquid, Pair, T0

T_B = 922.060498
C = 8.34 / 4
U = -7381.0 / 4 + C * (T0 - 1360)
S = -2.169 / 4 + C * ((T_B - 1360) / T_B + log(T0 / T_B))
THETA = 6.62607015e-34 * 299792458 * 1e6 / 1.380649e-23
BANDS = tuple((THETA / a, THETA / b) for a, b in [(19, 17.75), (31, 36.75)])
LI_NA = Pair(U, s=S, c=C)
LI_K = Pair(-3669.8138571596032, h=57.82207579917615, j=1097.8721361397215, modes=BANDS)
NA_K = Pair(-355 / 4, s=-2.541 / 4)
FLINAK = Liquid(
    ("LiF", "NaF", "KF"),
    (3.0, 3.8, 4.1),
    (LI_NA, LI_K, NA_K),
    (732.9, 1360),
    exponent=2 * atanh(0.08373576521193578) / log(4.1 / 3),
    motif=((1, 1, 3), -0.25759695136318056),
)
