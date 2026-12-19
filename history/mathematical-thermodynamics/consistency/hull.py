"""Joint composition stability over all independent-state input cases.

The normalized mixing Hessian is affine in 1/T, q(T) and q(Te) through
the three re-solved coefficients B. Enclose those quantities by one box.
"""
from itertools import product
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from vapors import p,E,TE,R,read,save,OUT
from coordination import setup
from asymmetry import Independent
from matched_spectra import IndependentVib
from joint_grid import PEAKS,LI,KF
from flinak_heat import rational,rat

def reconstruct(row):
    vib='spectrum' in row
    if vib:
        o=IndependentVib.__new__(IndependentVib)
        o.m,o.active=1.,True
        o.waves=[*PEAKS[row['spectrum']],LI[0],KF[0]]
    else:
        o=Independent.__new__(Independent)
        o.m=float(row['m'])
    o.s=np.log(float(row['q' if vib else 'ratio']))
    o.gap,o.delta=float(row['gap_K']),float(row['dh'])
    o.na,o.kind=8.34,'unequal'
    return setup(o)

def run():
    bounds=[]
    for file in ['independent','matched_spectra']:
        for row in read(OUT/(file+'.csv')):
            o=reconstruct(row)
            assert abs(o.fusion()-float(row['h_fus']))<1.e-6
            assert max(abs(o.drive(E,TE,True)))<1.e-8
            low=[]
            high=[]
            for j in range(2):
                t=[TE,1100.]
                if o.h(TE)[j]*o.h(1100.)[j]<0:t.append(brentq(lambda x:o.h(x)[j],TE,1100))
                q=[o.q(x)[j] for x in t]
                low.append(min(q))
                high.append(max(q))
            bounds.append([o.q(TE)[1],*low,*high])
    assert len(bounds)==2205
    vals=np.array(bounds)
    lower=vals.min(axis=0)[[0,1,2]]
    upper=vals.max(axis=0)[[0,3,4]]
    box=np.c_[np.floor(lower*100-1)/100,np.ceil(upper*100+1)/100]
    f=p.f
    Hh=sp.hessian(rational(f.h),(f.x,f.y))
    Hs=sp.hessian(rational(f.s),(f.x,f.y))
    results=[]
    for t,q0,u,v in product([TE,1100.],*box):
        B=f.B-np.linalg.solve(f.terms(E)[:,2:5],p.partial_pair(E)@np.array([o.q(TE)[0],q0]))
        H=Hh/(rat(t)*rat(R))-Hs/rat(R)
        H+=sp.hessian(sum(g*rat(c) for g,c in zip(f.features[2:5],B)),(f.x,f.y))
        H+=sp.hessian(f.x*(f.y*rat(u)+f.z*rat(v)),(f.x,f.y))
        results.append([t,q0,u,v,*B,f.positive_patches(H)])
    save('hull.csv','T qK_TE qNa_T qK_T B0 B1 B2 subdivisions',results)
    print('Verified',len(bounds),'cases at',len(results),'joint corners',box)
if __name__=='__main__':run()
