"""Run python joint_test.py. All energies J/mol, temperature K."""
import sys
from pathlib import Path
import csv
from itertools import product
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq, root
from observations import mixing, phase, hk
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
import thermal_pairs as p
R=p.R
TE=p.TE
E=p.E

def write(name,columns,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(columns.split())
        w.writerows(rows)

def background(k):
    return k*(1-k)*(-19251-1205*k+4732*k**2)

def offset(k,h):
    v=k*(1-k)
    return v@(h-background(k))/(v@v)

def hk_est(t):
    k,h,u=mixing(t)
    v=k*(1-k)
    b=offset(k,h)
    leave=np.array([offset(np.delete(k,i),np.delete(h,i)) for i in range(len(k))])
    # Bound the effect of a common +/-3% or +/-5% per series, treating
    # these as sensitivity scenarios motivated by the relative bar lengths.
    slope=offset(k,h*1.01)-b
    return b,leave,slope

def gap_input():
    lo,hi=hk_est(1176),hk_est(1360)
    c=(hi[0]-lo[0])/184
    print('offsets',lo,hi,'c',c)
    print('equal weight bound',884*1083/1176/1360,'observed',c/30.63)
    print('c bracket', c-(3*abs(lo[2])+5*abs(hi[2]))/184,
          c+(3*abs(lo[2])+5*abs(hi[2]))/184)
    print('leave one point per series', (hi[1].min()-lo[1].max())/184,
          (hi[1].max()-lo[1].min())/184)
    for t in [1176,1360]:
        k,h,u=mixing(t)
        print(t,'visible bar fractions',u/abs(h))
    return c

COLD=30.63
HOT=(hk_est(1360)[0]-hk_est(1176)[0])/184
class Joint(p.Thermal):
    """Hold Li-Na correction fixed. New Li-K shifts are zero at 1176 K.
    Modes per equimolar formula unit = m. gap is expressed in K.
    """
    def __init__(self,kind,m=1,hot=HOT,cold=COLD,na=8.34):
        self.na=na
        self.kind=kind
        self.m=m
        self.hot=hot
        self.cold=cold
        self.gap=0.
        self.s=0.
        if kind=='unequal':
            def match(z):
                self.gap,self.s=z
                return [(self.level(b)-self.level(a))/(b-a)-target for a,b,target in
                        [(884,1083,cold),(1176,1360,hot)]]
            z=root(match,[2000,3.5])
            assert z.success and max(abs(np.asarray(match(z.x))))<1e-7
            assert self.gap>0
        elif kind in ['equalL','equalH','finiteL','finiteH']:
            def error(g):
                self.gap=g
                if kind.startswith('finite'):
                    return (self.level(1360)-self.level(1176))/184-hot
                return (self.level(1083)-self.level(884))/199-cold
            mid=3000 if kind.startswith('finite') else 2350
            self.gap=brentq(error,*([0,mid] if kind.endswith('L') else [mid,30000]))
        self.B=p.f.B-np.linalg.solve(p.f.terms(E)[:,2:5],p.partial_pair(E)@self.q(TE))

    def level(self,T):
        return 4*self.m*R*self.gap*expit(self.s-self.gap/T)

    def h(self,T):
        if self.kind=='variance':
            k=self.hot*1176*1360*(1/1176-1/T)
        elif self.kind=='constant':
            k=self.cold*(T-1176)
        elif self.kind=='hot':
            k=self.hot*(T-1176)
        else:
            k=self.level(T)-self.level(1176)
        return np.array([self.na*(T-1360),k])

    def cp(self,T):
        u=self.gap/T
        c=4*self.m*R*u*u*expit(self.s-u)*expit(u-self.s)
        if self.kind=='constant':
            c=self.cold
        if self.kind=='hot':
            c=self.hot
        if self.kind=='variance':
            c=self.hot*1176*1360/T**2
        return np.array([self.na,c])

    def q(self,T):
        def flat(tb,th,c):
            return c/R*(-th*(1/T-1/tb)-np.log(T/tb))
        tn,tk=p.TB
        if self.kind=='variance':
            k=self.hot*1176*1360/R*((1/T-1/tk)/1176-(1/T**2-1/tk**2)/2)
        elif self.kind in ('constant','hot'):
            k=flat(tk,1176,self.cp(T)[1])
        else:
            def primitive(t):
                return -4*self.m*np.logaddexp(0,self.s-self.gap/t)-self.level(1176)/(R*t)
            k=primitive(T)-primitive(tk)
        return np.array([flat(tn,1360,self.na),k])

def phase_temp(model,j,li):
    X=np.zeros(3)
    X[0],X[j]=li,1-li
    def residual(t):
        return max(model.drive(X,t,False)[[0,j]])
    return brentq(residual,650,1320)

def model_set():
    return dict(prior=p.Thermal(cap=np.zeros(2),offset=0),
                previous=p.Thermal(),previous_LL=p.Thermal('modes'),
                previous_HH=p.Thermal('modes',branch=(1,1)),
                constant=Joint('constant'),hot=Joint('hot'),variance=Joint('variance'),
                noNa=Joint('variance',na=0),
                finiteL=Joint('finiteL',3),finiteH=Joint('finiteH',3),
                equalL=Joint('equalL',3),equalH=Joint('equalH',3),
                unequal=Joint('unequal'),unequal3=Joint('unequal',3))

def check(m):
    assert max(abs(m.drive(E,TE,True)))<1e-11
    assert abs(m.q(p.TB[0])[0])+abs(m.q(p.TB[1])[1])<1e-10
    assert abs(m.h(1176)[1])<1e-8
    for t in (TE,885,1083,1176,1360):
        d=.01
        assert np.allclose(-R*t*t*(m.q(t+d)-m.q(t-d))/(2*d),m.h(t),atol=.0002)
        assert np.allclose((m.h(t+d)-m.h(t-d))/(2*d),m.cp(t),atol=.00001)
        assert min(m.cp(t))>=0
    for X in [E,p.ANL]+[np.array(r[1:4])/100 for r in p.f.ROWS[2:]]:
        for anchored in (True,False):
            dr=np.array([m.drive(X,t,anchored) for t in np.linspace(TE,1100,48)])
            assert np.all(np.diff(dr,axis=0)<0)
    for j in [1,2]:
        assert all(abs(phase_temp(m,j,l)-phase_temp(p.Thermal(cap=np.zeros(2),offset=0),j,l))<.001
                   for l in [[.609823299],[.510319538]][j-1])
    m.certify()

def run():
    gap_input()
    models=model_set()
    table=[]
    details=[]
    cpdata=[]
    for label,m in models.items():
        if isinstance(m,Joint):
            check(m)
        for k,l,r,obs,u in [(.25,1158,1344,69.05,4.61),(.5,884,1083,77.06,5.75),(.75,1157,1330,74.95,5.46)]:
            pr=(1-k)*64.183+k*71.965+k*(1-k)*(m.h(r)-m.h(l))[1]/(r-l)
            cpdata.append([label,k,l,r,obs,u,pr,pr-obs])
    write('capacities.csv','model xKF low_K high_K Cp error Cp_model residual',cpdata)
    for name,model in models.items():
        row=[name]
        for T in [1121,1176,1360]:
            if T==1121:
                k,h,u=p.DATA.T
            else:
                k,h,u=mixing(T)
            pred=background(k)+k*(1-k)*model.h(T)[1]
            row.extend(p.metrics(pred-h))
            row.append(sum(abs(pred-h)<=u))
            for a,b,c,d in zip(k,h,u,pred):
                details.append([name,'mixing',T,1-a,b,c,d,d-b])
        for j in (1,2):
            li,obs=phase(j)
            pred=np.array([phase_temp(model,j,v) for v in li])
            row.extend(p.metrics(pred-obs))
            for a,b,c in zip(li,obs,pred):
                details.append([name,p.f.NAMES[j],None,a,b,None,c,c-b])
        row.extend([(model.h(b)-model.h(a))[1]/(4*(b-a)) for a,b in [(884,1083),(1176,1360)]])
        row.extend([model.fusion(),*p.scores(model)[1],model.liquidus(p.ANL),model.eutectic()[2]])
        row.extend([(E@p.CP_PURE+p.PAIRS@model.cp(t))/(E@p.MASS) for t in [773.15,973.15]])
        print(name,np.round(row[1:],2))
        table.append(row)
    write('joint_scores.csv','model H1121_rms H1121_max H1121_in H1176_rms H1176_max H1176_in H1360_rms H1360_max H1360_in TNa_rms TNa_max TK_rms TK_max Cp_cold Cp_hot Hfus rms_DB max_DB ANL_K free_Te Cp773 Cp973',table)
    write('observations.csv','model property T_K xLi observed error prediction residual',details)
if __name__=='__main__':
    run()
