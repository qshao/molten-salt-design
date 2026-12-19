"""Enclose the spectral Cp contribution over a continuous interval."""
from fractions import Fraction as Q
import numpy as np
from vapors import R,save,TE
from vibration import PEAKS,LI,KF

# Exact post-2019 SI values, with wavelengths in micrometers.
HC_K=Q('6.62607015e-34')*299792458*10**6/Q('1.380649e-23')
def oscillator(wavelength,t):
    # C/R = [sinh(y)/y]^-2, y=theta/(2T). Truncate the positive
    # series for sinh(y)/y and bound its tail by a geometric series.
    y=HC_K/(2*t*Q(str(wavelength)))
    assert 0<y<1
    term=total=Q(1)
    for i in range(1,7):
        term*=y*y/((2*i)*(2*i+1))
        total+=term
    ratio=y*y/(14*15)
    lo=1/(total+term*ratio/(1-ratio))**2
    hi=1/total**2
    assert 0<lo<hi<1
    return lo,hi

def run():
    data=[]
    for name,peaks in PEAKS.items():
        for low in range(732,1360,5):
            high=min(low+5,1360)
            # Every individual oscillator Cp increases in T. Use the lower
            # endpoint for both positive terms and the upper for both negative.
            lower=(sum(oscillator(x,low)[0] for x in peaks)
                   -sum(oscillator(x,high)[1] for x in [LI[0],KF[0]]))/2
            assert lower>0
            data.append([name,low,high,float(lower),float(lower)*R])
        print(name,'proven interval minimum at least',min(r[-1] for r in data if r[0]==name))
    save('positive_intervals.csv','spectrum T1 T2 lower_over_R lower_J_mol_K',data)
if __name__=='__main__':run()
