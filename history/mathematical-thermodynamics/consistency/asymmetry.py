"""Independent two-state entropy closure with a floating excited-state weight."""
from contextlib import redirect_stdout
import io
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from joint_grid import (Offset,Joint,TB,CENTER,SCALE,PHASE_X,PHASE_T,phase_temp,BASE,slope,
                        TE,E,p,R,GRID_X,BATCH,metrics)
from vapors import save
from adversary import secants,W
from coordination import setup

class Independent(Offset,Joint):
    def __init__(self,m,hot,dh,sweep=True):
        self.m,self.na,self.kind,self.delta=m,8.34,'unequal',dh
        def err(x):
            d,s=x
            gibbs=R*TB*(np.logaddexp(0,s)-np.logaddexp(0,s-d/TB))
            h0=R*d*expit(s-d/1176)
            return [(-.737*TB+dh+m*(gibbs-h0))/TB,m*secants(d,s)[3]-hot]
        starts=[[2200,3.],[900,0.],[4500,7.],[10000,14.],[5000,-3.],[25000,30.]]
        solutions=[]
        for start in starts if sweep else starts[:1]:
            fit=least_squares(err,start,bounds=([1.,-15.],[50000.,50.]),gtol=1.e-12,
                              ftol=1.e-12,xtol=1.e-12,x_scale=[2000.,2.])
            if fit.success and max(abs(fit.fun))<1.e-7:
                if all(np.linalg.norm(fit.x-q)>.001 for q in solutions):solutions.append(fit.x)
        if len(solutions)!=1:raise ValueError(len(solutions))
        self.gap,self.s=solutions[0]
        setup(self)

def run():
    rows=[]
    for m in [.5,1,2]:
        for i,a in enumerate(np.linspace(-1,1,21)):
            for j,b in enumerate(np.linspace(-1,1,21)):
                h1,h2=CENTER+SCALE*[a,b]
                dh=h1-CENTER[0]
                hot=(h2-h1)/184
                try:o=Independent(m,hot,dh)
                except ValueError as e:
                    if not (len(e.args)==1 and isinstance(e.args[0],int)):raise
                    rows.append([m,i,j,hot,dh,e.args[0]]+['']*16)
                    continue
                assert abs(o.q(TB)[1])<1.e-10 and abs(o.h(1176.)[1]/4-dh)<1.e-8
                assert np.max(abs(o.drive(E,TE,True)))<1.e-9
                assert abs((o.h(1360.)[1]-o.h(1176.)[1])/736-hot)<1.e-7
                for t in [TE,TB,983.,1176.,1360.]:
                    dt=.002
                    assert np.allclose((o.h(t+dt)-o.h(t-dt))/(2*dt),o.cp(t),atol=1.e-5)
                    assert np.allclose(-R*t*t*(o.q(t+dt)-o.q(t-dt))/(2*dt),o.h(t),atol=.0003)
                interval=m*secants(o.gap,o.s)
                err=np.array([phase_temp(o,2,x) for x in PHASE_X])-PHASE_T
                k,h,u=p.DATA.T
                res=k*(1-k)*o.h(1121)[1]+p.BASE-h
                t=np.arange(775.,1361.)
                cp=o.cp(t[0])[1]/4
                y=expit(o.s-o.gap/t)
                curve=m*R*(o.gap/t)**2*y*(1-y)
                assert abs(curve[0]-cp)<1.e-8 and min(curve)>0
                assert np.sum(np.diff(np.sign(np.diff(curve)))!=0)<=1
                if i in [0,10,20] and j in [0,10,20]:
                    with redirect_stdout(io.StringIO()):o.certify()
                    branch=np.array([phase_temp(o,2,x) for x in GRID_X])
                    assert np.all(np.diff(branch[:101])<0) and np.all(np.diff(branch[100:])>0)
                    for x in BATCH:
                        dr=np.array([o.drive(x,t,True) for t in np.linspace(TE,1100,100)])
                        assert np.all(np.diff(dr,axis=0)<0)
                rows.append([m,i,j,hot,dh,1,o.gap,np.exp(o.s),interval[-1],interval[:3]@W,
                             BASE+slope(o),o.fusion(),*metrics(err),*metrics(res),o.liquidus(p.ANL),
                             *p.scores(o)[1],t[np.argmax(curve)],max(curve),max(abs(curve[2:]-curve[:-2]))])
            print('independent',m,i,flush=True)
    fields='m i j hot dh n_roots gap_K ratio pooled_excess D0 direct_Cp h_fus phi_rms phi_max H_rms H_max ANL_K db_rms db_max tmax peak max_drop2K'
    assert len(rows)==1323 and all(len(r)==len(fields.split()) for r in rows)
    save('independent.csv',fields,rows)
if __name__=='__main__':run()
