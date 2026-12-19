# ruff: noqa: E402, F401
"""Study 30 background with frozen transfer and crystal functions."""

from pathlib import Path
import sys
from functools import partial
from dataclasses import replace

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent / "statistical_network"))
from base29 import R, prior
from pathscores import MAIN
from plane28 import X, N
from vapor28 import feed, U, T, pure
from symbolic28 import SPRING, D, EH

save = partial(prior.save, folder=HERE / "results")
BG = {"trace": MAIN.crust("LNKC"), "off": replace(MAIN, response="off").crust("LNKC")}
