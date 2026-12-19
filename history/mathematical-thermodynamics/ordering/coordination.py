"""Entropy and coordination checks for equimolar LiF-KF. See coordination.tex."""
import numpy as np
from scipy.optimize import least_squares, linprog, brentq, minimize
from scipy.special import xlogy
from cooperative import Cooperative, band
from matched import T, H, SD, BASE, fit, hot_data
from joint_test import R, p, E, TE, phase, phase_temp, write, OUT, Joint

TB=p.TB[1]
COLD=30.63/4
DS=4.31/4
CP,SE,A=fit(T,H,SD**-2)
SREF=-2.948/4  # inherited binary entropy at x_KF=0.5
LIMIT=R*np.log(2)

def shells():
    # Reciprocity for the two cation-fluoride contacts per F. No factor of 1/2
    # for sharing after counting each edge from its cation end.
    li,k=3./2,4.1/2
    q=li/(li+k)
    mean=li+k
    rows=[]
    for degrees in [[3,4],[2,3,4,5,6]]:
        # Which shells contain both cations? Vary joint counts freely.
        pairs=np.array([(i,n-i) for n in degrees for i in range(n+1)])
        mixed=(pairs.min(axis=1)>0).astype(float)
        def extremum(c,mat,targets):
            f=linprog(c,A_eq=mat,b_eq=targets,bounds=(0,None))
            assert f.success
            return f.fun
        mat=np.vstack([np.ones(len(pairs)),pairs.T])
        lo=extremum(mixed,mat,[1,li,k])
        hi=-extremum(-mixed,mat,[1,li,k])
        # Random assignment conditional on degree, with contact probability q.
        d=np.array(degrees)
        y=1-q**d-(1-q)**d
        reg=np.vstack([np.ones(len(d)),d])
        rows.append([min(d),max(d),mean,q,lo,hi,extremum(y,reg,[1,mean]),-extremum(-y,reg,[1,mean])])
    write('shell_bounds.csv','min_degree max_degree mean_degree Li_contact min_fraction max_fraction random_min random_max',rows)
    assert np.allclose(np.array(rows)[:,4:6],[[0,1],[0,1]])
    return rows[0][-1]

def deficit(m,t):
    z=m.order(t)
    return m.m*R*(xlogy(1+z,1+z)+xlogy(1-z,1-z))/2

def background(m):
    # S^E(T) = S_background - deficit(T), evaluated at the inherited G anchor.
    return SREF+R*m.raw(TB,m.order(TB))/4-m.level(1176)/(4*TB)

def setup(o):
    o.B=p.f.B-np.linalg.solve(p.f.terms(E)[:,2:5],p.partial_pair(E)@o.q(TE))
    return o

class Closure(Cooperative):
    """Use inherited G(Tb) and H(1176) and a specified residual excess entropy.
    No low-temperature Cp or ternary fusion datum enters the two equations.
    """
    def __init__(self,n,hot,s=0.,full=True):
        self.kind='cooperative'
        self.na=8.34
        self.m=n
        def err(a):
            self.field,self.J=a
            return np.array([background(self)-s,band(self,1176,1360)-hot])
        starts=[[250,800],[20,1200],[800,300],[200,1500],[1200,100],[80,400]]
        solutions=[]
        for start in starts if full else starts[:1]:
            r=least_squares(err,start,bounds=([.001,0],[6000,2500]),gtol=1e-12,xtol=1e-12,ftol=1e-12)
            if r.success and max(abs(err(r.x)))<1e-7:
                if all(np.linalg.norm(r.x-x)>.001 for x in solutions):
                    solutions.append(r.x)
        if len(solutions)!=1:
            raise ValueError((n,hot,s,solutions))
        self.field,self.J=solutions[0]
        setup(self)

def slope(m):
    return A@np.array([m.h(t)[1]/4 for t in T])

def checks(m):
    assert abs(m.q(TB)[1])<1.e-10 and abs(m.h(1176)[1])<1.e-7
    assert np.max(abs(m.drive(E,TE,True)))<1.e-9
    for t in [TE,TB,818.15,950.,1050.,1176.,1360.]:
        dt=.002
        assert np.allclose((m.h(t+dt)-m.h(t-dt))/(2*dt),m.cp(t),rtol=1e-6,atol=1e-5)
        assert np.allclose(-R*t*t*(m.q(t+dt)-m.q(t-dt))/(2*dt),m.h(t),atol=.001,rtol=1e-6)
        if isinstance(m,Cooperative):
            sex=SREF+m.h(t)[1]/(4*t)-R*m.q(t)[1]/4
            assert abs(sex+deficit(m,t)-background(m))<1e-7
            assert 0<=m.cp(t)[1]/4<1.5*R*m.m
    m.certify()
    grid=np.r_[np.linspace(.01,.510319538,101),np.linspace(.510319538,.99,101)[1:]]
    temps=np.array([phase_temp(m,2,x) for x in grid])
    assert np.all(np.diff(temps[:101])<0) and np.all(np.diff(temps[100:])>0)
    for X in [E,p.ANL]+[np.array(r[1:4])/100 for r in p.f.ROWS[2:]]:
        arr=np.array([m.drive(X,t,True) for t in np.linspace(TE,1100,100)])
        assert np.all(np.diff(arr,axis=0)<0)

def score(label,o):
    checks(o)
    x,obs=phase(2)
    phase_err=np.array([phase_temp(o,2,v) for v in x])-obs
    k,h,u=p.DATA.T
    mix=k*(1-k)*o.h(1121)[1]+p.BASE-h
    cp=band(o,884,1083)
    raw=slope(o)+BASE
    d=band(o,800,850)-band(o,1025,1075)
    grid=np.arange(775,1361)
    y=np.array([o.cp(t)[1]/4 for t in grid])
    if isinstance(o,Cooperative):
        param=[o.m,o.field,o.J,background(o),deficit(o,TB),deficit(o,818.15)]
        step=(o.cp(o.J-1)[1]-o.cp(o.J+1)[1])/4 if 776<=o.J<=1359 else np.nan
        assert np.max(y)<1.5*R*o.m
    else:
        param=[np.nan]*6
        step=np.nan
    return [label,*param,cp,(cp-COLD)/DS,raw,(raw-CP)/SE,band(o,1176,1360),d,
            max(y),grid[np.argmax(y)],step,*p.metrics(phase_err),*p.metrics(mix),
            int((abs(mix)<=u).sum()),o.fusion(),o.liquidus(p.ANL),*p.scores(o)[1]]

def mild(n,hot,scale):
    # Reduce J/h to suppress the sharp small-field crossover. Express T in
    # units of J in the self-consistency equation to see why h/J sets shape.
    o=Cooperative(n,hot,COLD,scales=[DS,scale])
    def slack(v):
        o.field,o.J=v*1000
        return 1-np.abs([(band(o,884,1083)-COLD)/DS,(band(o,1176,1360)-hot)/scale])
    candidates=[]
    for start in [[.1,1],[.03,1.12],[.25,.55],[.6,.2],[.4,.6]]:
        r=minimize(lambda x:x[1]/x[0],start,bounds=[(.000001,6),(0,2.5)],
                   constraints=[dict(type='ineq',fun=slack)],method='SLSQP',options={'ftol':1.e-11})
        if r.success and min(slack(r.x))>=-1.e-7:
            candidates.append(r)
    assert candidates
    r=min(candidates,key=lambda a:a.fun)
    assert min(slack(r.x))>=-1.e-7
    return setup(o)

def run():
    hot,scale=hot_data()
    f=shells()
    print('mixed centers',f,'pooled and direct central lower limits',COLD/(1.5*R),(CP-BASE)/(1.5*R))
    exact=brentq(lambda m:band(Closure(m,hot,full=False),884,1083)-COLD,3,16)
    print('zero-background root',exact)
    cases={'inverse_square':Joint('variance',hot=4*hot)}
    for n,name in [(.5,'Li'),(f,'mixed'),(1.,'F'),(2.,'two')]:
        cases['pooled_'+name]=Cooperative(n,hot,COLD,scales=[DS,scale])
        cases['direct_'+name]=Cooperative(n,hot,CP-BASE,raw=True,scales=[SE,scale])
        cases['closed_'+name]=Closure(n,hot)
    for n,name in [(f,'mixed'),(1.,'F'),(2.,'two')]:
        cases['mild_'+name]=mild(n,hot,scale)
    cases['closed_root']=Closure(exact,hot)
    rows=[score(k,v) for k,v in cases.items()]
    write('coordination_scores.csv','case m h_K J_K Sbackground deficit_Tb deficit_818 pooled_CpE pooled_scaled_error direct_Cp direct_scaled_error hot_CpE difference peak_CpE grid_peak_K step_at_J LiK_RMS LiK_worst H1121_RMS H1121_worst H1121_within Hfus ANL_K DB_RMS DB_worst',rows)
    sens=[]
    for m in [f,1.,2.]:
        for hi in [hot-scale,hot,hot+scale]:
            for s in [-.5,0.,.5]:
                try:
                    o=Closure(m,hi,s)
                    vals=[o.field,o.J,band(o,884,1083),slope(o)+BASE,o.fusion(),band(o,800,850)-band(o,1025,1075)]
                except ValueError as e:
                    print('unresolved',e)
                    vals=[np.nan]*6
                sens.append([m,hi,s,*vals])
    write('coordination_sensitivity.csv','m hot_target Sbackground h_K J_K pooled_CpE direct_Cp Hfus difference',sens)
    profile=[]
    for n in np.linspace(.5,2,61):
        for name in ['pooled','direct','closed']:
            if name=='closed':
                m=Closure(n,hot,full=False)
            else:
                raw=(name=='direct')
                m=Cooperative(n,hot,CP-BASE if raw else COLD,raw=raw,scales=[SE if raw else DS,scale])
            profile.append([name,n,m.field,m.J,background(m),deficit(m,TB),band(m,884,1083),
                            slope(m)+BASE,band(m,1176,1360),m.fusion(),band(m,800,850)-band(m,1025,1075)])
    write('coordination_profile.csv','case m h_K J_K Sbackground deficit_Tb pooled_CpE direct_Cp hot_CpE Hfus difference',profile)
    return f,cases,profile

if __name__=='__main__':
    run()
