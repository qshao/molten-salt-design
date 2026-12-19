"""Compute the three-temperature-window contrast from measured total heat capacities.

Each input is an interval mean in J/mol/K for equimolar liquid LiF-KF.
No point measurements or inferred experimental uncertainties are bundled.
"""
import argparse
import csv
from pathlib import Path
import numpy as np

T=np.array([800.,1000.,1250.])
s=1/(T*(T+50))
W=(s[1]-s[2])/(s[0]-s[2])
WEIGHT=np.array([-W,1.,W-1])
SLOPE=WEIGHT@(T+25.-1000.)
ROOT=Path(__file__).resolve().parent

def compute(cp,cov=None,err=None,drift=0.,slope=0.):
    C=np.asarray(cp,float)
    if C.shape!=(3,) or not np.all(np.isfinite(C)) or np.any(C<=0):
        raise ValueError('Provide three positive finite mean heat capacities in J/mol/K.')
    if not np.isfinite(drift) or drift<0 or not np.isfinite(slope):
        raise ValueError('Use a signed background slope and a nonnegative remaining slope bound.')
    D=WEIGHT@C-slope*SLOPE
    if cov is None:
        sd=None
    else:
        mat=np.asarray(cov,float)
        if mat.shape!=(3,3) or not np.all(np.isfinite(mat)) or not np.allclose(mat,mat.T,atol=1.e-12,rtol=1.e-12):
            raise ValueError('A symmetric 3-by-3 covariance matrix is required.')
        if np.linalg.eigvalsh(mat).min() < -1.e-12:
            raise ValueError('The covariance matrix must be positive semidefinite.')
        sd=np.sqrt(max(0.,WEIGHT@mat@WEIGHT))
    if err is None:
        return D,sd,None
    delta=np.asarray(err,float)
    if delta.shape!=(3,) or np.any(delta<0) or not np.all(np.isfinite(delta)):
        raise ValueError('Supply three nonnegative absolute error bounds.')
    width=np.abs(WEIGHT)@delta+abs(SLOPE)*drift
    return D,sd,(D-width,D+width)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('Cp',type=float,nargs=3,help='interval means for 800–850, 1000–1050 and 1250–1300 K')
    p.add_argument('--bounds',type=float,nargs=3,help='absolute error limits for the three means')
    p.add_argument('--cov',type=Path,help='3 by 3 numeric CSV covariance in (J/mol/K)^2, no header')
    p.add_argument('--slope',type=float,default=0.,help='known non-mechanism linear slope to subtract, J/mol/K^2')
    p.add_argument('--drift',type=float,default=0.,help='upper bound on remaining linear drift magnitude, J/mol/K^2')
    a=p.parse_args()
    if a.bounds is None and a.drift:p.error('Include --bounds to combine bounded drift with three absolute limits.')
    cov=None if a.cov is None else np.loadtxt(a.cov,delimiter=',')
    D,sd,interval=compute(a.Cp,cov,a.bounds,a.drift,a.slope)
    print(f'D0 = {D:.5f} J/mol/K')
    if sd is not None:print(f'Random standard uncertainty from covariance alone = {sd:.5f} J/mol/K')
    if interval is None:
        print('No bounded-error comparison. Supply --bounds and account for background and drift.')
        return
    lo,hi=interval
    print(f'Bounded interval [{lo:.5f}, {hi:.5f}] J/mol/K. Covariance is reported separately.')
    print('Conditional comparisons use nominal composition and the archived hot-enthalpy range.')
    print('Inverse square', 'overlaps' if lo<=0<=hi else 'outside interval')
    with (ROOT/'results'/'tolerances.csv').open() as f:
        for r in csv.DictReader(f):
            if r['hypothesis']=='inverse':continue
            above=lo>float(r['upper'])
            print('Independent',r['hypothesis'],'above ceiling' if above else 'ceiling inconclusive')
    with (ROOT/'results'/'comparison.csv').open() as f:
        for r in csv.DictReader(f):
            if r['name'] not in ['V46_1_2','V51_1_2']:continue
            overlap=lo<=float(r['D0_high']) and hi>=float(r['D0_low'])
            print(r['name'],'overlaps grid' if overlap else 'outside sampled grid')
    print('Overlap alone cannot identify a molecular mechanism.')

if __name__=='__main__':main()
