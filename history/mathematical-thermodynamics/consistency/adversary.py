"""Test whether independent, unequally weighted states can imitate cooperativity."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from vapors import save,R,p,E,TE,metrics
from joint_grid import Joint,TB,CENTER,PHASE_X,PHASE_T,phase_temp,BASE,slope,GRID_X
from curvature import contrast
from coordination import COLD

HOT=np.diff(CENTER)[0]/184
A=np.array([800.,1000.,1250.,1176.,884.])
B=np.array([850.,1050.,1300.,1360.,1083.])
W=contrast(A[:3],B[:3],True)
def secants(gap,s):
    return R*gap*(expit(s-gap/B)-expit(s-gap/A))/(B-A)
def roots(s):
    def f(gap):
        c=secants(gap,s)
        return c[4]/c[3]-COLD/HOT
    x=np.linspace(50,17000,1501)
    y=np.array([f(d) for d in x])
    return [brentq(f,a,b) for a,b,z in zip(x,x[1:],y[:-1]*y[1:]) if z<0]

def run():
    rows=[]
    for ratio in [30,31,32,64,128,256,512,1024,2048,4096,8192,16384]:
        s=np.log(ratio)
        for j,d in enumerate(roots(s)):
            v=secants(d,s)
            m=HOT/v[3]
            o=Joint.__new__(Joint)
            o.m,o.s,o.gap,o.na,o.kind=m,s,d,8.34,'unequal'
            o.B=p.f.B-np.linalg.solve(p.f.terms(E)[:,2:5],p.partial_pair(E)@o.q(TE))
            temps=np.arange(775,1361,1)
            z=np.array([o.cp(t)[1]/4 for t in temps])
            c=np.array([(o.h(b)[1]-o.h(a)[1])/(4*(b-a)) for a,b in zip(A,B)])
            assert np.allclose(c,v*m) and np.allclose(c[3:],[HOT,COLD])
            err=np.array([phase_temp(o,2,x) for x in PHASE_X])-PHASE_T
            k,h,u=p.DATA.T
            res=k*(1-k)*o.h(1121)[1]+p.BASE-h
            # State entropy with the high-temperature reference subtracted.
            bg=-.737+m*(R*(np.logaddexp(0,s)-np.logaddexp(0,s-d/TB))-R*d*expit(s-d/1176)/TB)
            rows.append([ratio,j,d,s,m,bg,*c[:3],W@c[:3],o.fusion(),BASE+slope(o),
                         *metrics(err),*metrics(res),max(z),temps[z.argmax()]])
    save('adversary.csv','q branch gap_over_R logq m background C1 C2 C3 D0 Hfus direct phi_rms phi_max H_rms H_max peak tpeak',rows)
    for row in rows:
        if row[1]==1:print(row[0],np.round([*row[4:6],*row[9:14]],3))
if __name__=='__main__':run()
