"""Mean-field thermal modes for LiF-KF. Run after matched.py."""
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import xlogy
from matched import hot_data, fit, T, H, SD, BASE
from joint_test import Joint, p, TE, E, R, phase_temp, phase, write, mixing

class Cooperative(Joint):
    """Field and coupling divided by R, in K. Internal order z in [-1,1]."""
    def __init__(self,m,hot,cold,raw=False,scales=None):
        self.kind='cooperative'
        self.na=8.34
        self.m=m
        a=fit(T,H,SD**-2)[2]
        def err(params):
            self.field,self.J=params
            cool=(a@np.array([self.level(t) for t in T])/4 if raw else
                  (self.level(1083)-self.level(884))/(4*199))
            delta=np.array([cool-cold,(self.level(1360)-self.level(1176))/(4*184)-hot])
            return delta if scales is None else delta/scales
        self.solutions=[]
        fits=[]
        for start in [[180,650],[20,1100],[600,100],[1800,400],[220,1200],[2,980],[120,860]]:
            result=least_squares(err,start,bounds=([.001,0],[6000,2500]),xtol=1e-12,gtol=1e-12,ftol=1e-12)
            if result.success:
                fits.append(result)
            if result.success and max(abs(np.array(err(result.x))))<1e-6:
                if all(np.linalg.norm(result.x-u)>.001 for u in self.solutions):
                    self.solutions.append(result.x)
        if scales is not None and fits:
            self.solutions=[min(fits,key=lambda r:r.cost).x]
        if not self.solutions:
            raise ValueError("no match with positive field and nonnegative coupling in multistart")
        self.field,self.J=self.solutions[0]
        self.B=p.f.B-np.linalg.solve(p.f.terms(E)[:,2:5],p.partial_pair(E)@self.q(TE))

    def order(self,t):
        # Positive field selects the positive global minimum. Positive branch
        # is unique since tanh((field+J*z)/t)-z is concave for z>=0.
        z=brentq(lambda z:z-np.tanh((self.field+self.J*z)/t),0.,1.,xtol=1e-14)
        assert 0<z<1 and t>self.J*(1-z*z)
        return z

    def level(self,t):
        z=self.order(t)
        return -4*self.m*R*(self.field*z+self.J*z*z/2)

    def cp(self,t):
        z=self.order(t)
        den=t*(t-self.J*(1-z*z))
        return np.array([self.na,4*self.m*R*(self.field+self.J*z)**2*(1-z*z)/den])

    def raw(self,t,z):
        entropy=(xlogy(1+z,1+z)+xlogy(1-z,1-z))/2
        return 4*self.m*(entropy-(self.field*z+self.J*z*z/2)/t)

    def q(self,t):
        tn,tk=p.TB
        def primitive(t):
            return self.raw(t,self.order(t))-self.level(1176)/(R*t)
        return np.array([self.na/R*(-1360*(1/t-1/tn)-np.log(t/tn)),primitive(t)-primitive(tk)])

def band(m,l,r):
    return (m.h(r)[1]-m.h(l)[1])/(4*(r-l))

def run():
    hot,scale=hot_data()
    slope,se,a=fit(T,H,SD**-2)
    candidates={'variance':Joint('variance',hot=4*hot),
                'low_equal':Joint('finiteL',3,hot=4*hot),
                'high_equal':Joint('finiteH',3,hot=4*hot)}
    for n in [1,2,3]:
        candidates['unequal'+str(n)]=Joint('unequal',n,hot=4*hot)
        candidates['cooperative'+str(n)]=Cooperative(n,hot,30.63/4)
    for n in (1,2,3):
        try:
            candidates['raw'+str(n)]=Cooperative(n,hot,slope-BASE,raw=True)
        except ValueError as exc:
            print("raw",n,exc)
    # Allow a nonzero mismatch for the single-mode direct fit. Two and
    # three modes already solve both equations, even with nonzero scales.
    candidates['weighted1']=Cooperative(1,hot,slope-BASE,raw=True,scales=[se,scale])
    print("solutions",[(key,v.solutions) for key,v in candidates.items() if isinstance(v,Cooperative)])
    rows=[]
    predictions=[]
    ratio=800*850/(1025*1075)
    for name,m in candidates.items():
        for t in (TE,800.,850.,940.,1000.,1100.,1176.,1360.):
            dt=.01
            assert np.allclose((m.h(t+dt)-m.h(t-dt))/(2*dt),m.cp(t),atol=.0001)
            assert np.allclose(-R*t*t*(m.q(t+dt)-m.q(t-dt))/(2*dt),m.h(t),atol=.0003)
            if isinstance(m,Cooperative):
                assert np.min(m.raw(t,np.linspace(-1,1,8001)))>=m.raw(t,m.order(t))-1e-10
        assert max(abs(m.drive(E,TE,True)))<1e-10
        m.certify()
        for X in [E,p.ANL]+[np.array(r[1:4])/100 for r in p.f.ROWS[2:]]:
            dr=np.array([m.drive(X,t,True) for t in np.linspace(TE,1100,100)])
            assert np.all(np.diff(dr,axis=0)<0)
        grid=np.r_[np.linspace(.01,.510319538,101),np.linspace(.510319538,.99,101)[1:]]
        temps=np.array([phase_temp(m,2,x) for x in grid])
        assert np.all(np.diff(temps[:101])<0) and np.all(np.diff(temps[100:])>0)
        x,obs=phase(2)
        residual=np.array([phase_temp(m,2,v) for v in x])-obs
        Cp=BASE+a@np.array([m.h(t)[1]/4 for t in T])
        cold,warm=band(m,800,850),band(m,1025,1075)
        vals=[m.cp(t)[1]/4 for t in np.arange(775.,1361.)]
        k,h,u=p.DATA.T
        err=k*(1-k)*m.h(1121)[1]+p.BASE-h
        fields=[m.field,m.J] if isinstance(m,Cooperative) else [m.gap,m.s]
        row=[name,*fields,Cp,*p.metrics(residual),*p.metrics(err),m.fusion(),*p.scores(m)[1],
             m.liquidus(p.ANL),m.eutectic()[2],cold,warm,cold-warm,ratio*cold-warm,band(m,1176,1360),
             np.argmax(vals)+775,max(vals),*p.scores(m,False)[1]]
        print(name,np.round(row[1:],3))
        rows.append(row)
        predictions.extend([[name,t,v] for t,v in enumerate(vals,775)])
    write('mechanisms.csv','model field_or_gap_K J_K_or_logweight effective_Cp LiK_RMS LiK_worst H1121_RMS H1121_worst Hfus DB_RMS DB_worst ANL_K free_Te cool warm difference scaled_difference hot_mean max_CpE_at_K max_CpE free_DB_RMS free_DB_worst',rows)
    write('mechanism_curves.csv','model T Cp_excess',predictions)
    # The published correlation and the hot secant are calibration inputs.
    # Vary both calibration inputs by one working scale in either direction.
    alt=[]
    for n in (1,2,3):
        for low in [30.63/4-4.31/4,30.63/4,30.63/4+4.31/4]:
            for high in [hot-scale,hot,hot+scale]:
                try:
                    m=Cooperative(n,high,low)
                except ValueError:
                    alt.append([n,low,high,*([np.nan]*5)])
                    continue
                if len(m.solutions)>1:
                    print('multiple',n,low,high,m.solutions)
                alt.append([n,low,high,m.field,m.J,m.fusion(),band(m,800,850),band(m,1025,1075)])
    write('cooperative_scenarios.csv','m cool_target hot_target field_K J_K Hfus cool warm',alt)
    print('ranges',np.nanmin(alt,axis=0),np.nanmax(alt,axis=0))
if __name__=='__main__':
    run()
