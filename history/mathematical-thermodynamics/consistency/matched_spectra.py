"""Give independent states the same two vibrational shifts as the leading spectra."""
import contextlib
import io
import numpy as np
from vapors import save,read,OUT
from joint_grid import (CENTER,SCALE,TB,PEAKS,LI,KF,modes,TE,E,R,p,phase_temp,
                        PHASE_T,PHASE_X,BASE,slope,metrics,GRID_X,BATCH)
from asymmetry import Independent
from coordination import setup,band,COLD,DS
from curvature import contrast

class IndependentVib(Independent):
    def __init__(self,tag,hot,dh):
        self.waves=[*PEAKS[tag],LI[0],KF[0]]
        self.active=False
        v0=self.vib(1176.)[1]
        q0=self.vib(TB)[0]
        change=(self.vib(1360.)[1]-v0)/184
        # A + Ho(1176)+Hv(1176) = Href + dh.
        # A + go(Tb)+gv(Tb) = Href - Tb*Sref.
        super().__init__(1.,hot-change,dh+q0-v0)
        self.delta=dh
        self.active=True
        setup(self)
    def vib(self,t):
        return modes(self.waves,t,2)
    def h(self,t):
        out=super().h(t)
        if self.active:out[1]+=4*(self.vib(t)[1]-self.vib(1176.)[1])
        return out
    def cp(self,t):
        out=super().cp(t)
        out[1]+=4*self.vib(t)[2]
        return out
    def q(self,t):
        out=super().q(t)
        if self.active:
            h=self.vib(1176.)[1]
            out[1]+=4/R*((self.vib(t)[0]-h)/t-(self.vib(TB)[0]-h)/TB)
        return out

def run():
    rows=[]
    edges=np.array([800.,1000.,1250.])
    w=contrast(edges,edges+50,True)
    for tag in PEAKS:
        for i,a in enumerate(np.linspace(-1,1,21)):
            for j,b in enumerate(np.linspace(-1,1,21)):
                h1,h2=CENTER+SCALE*[a,b]
                hot=(h2-h1)/184
                dh=h1-CENTER[0]
                o=IndependentVib(tag,hot,dh)
                assert abs(band(o,1176.,1360.)-hot)<1.e-6
                assert abs(o.h(1176.)[1]/4-dh)<1.e-7 and abs(o.q(TB)[1])<1.e-9
                assert max(abs(o.drive(E,TE,True)))<1.e-9
                for t in (TE,TB,983.,1176.,1360.):
                    dt=.002
                    assert np.allclose((o.h(t+dt)-o.h(t-dt))/(2*dt),o.cp(t),atol=1.e-5)
                    assert np.allclose(-R*t*t*(o.q(t+dt)-o.q(t-dt))/(2*dt),o.h(t),atol=.0003)
                if i in [0,10,20] and j in [0,10,20]:
                    with contextlib.redirect_stdout(io.StringIO()):o.certify()
                    branch=np.array([phase_temp(o,2,x) for x in GRID_X])
                    assert np.all(np.diff(branch[:101])<0) and np.all(np.diff(branch[100:])>0)
                    for x in BATCH:
                        dr=np.array([o.drive(x,t,True) for t in np.linspace(TE,1100,100)])
                        assert np.all(np.diff(dr,axis=0)<0)
                err=np.array([phase_temp(o,2,x) for x in PHASE_X])-PHASE_T
                k,h,u=p.DATA.T
                res=k*(1-k)*o.h(1121)[1]+p.BASE-h
                C=np.array([band(o,t,t+50.) for t in edges])
                grid=np.arange(775.,1361.)
                x=(o.gap/grid-o.s)/2
                v=np.array([o.vib(t)[2] for t in grid])
                cp=R*(o.gap/(2*grid)/np.cosh(x))**2+v
                assert min(cp)>0
                rows.append([tag,i,j,hot,dh,o.gap,np.exp(o.s),band(o,884.,1083.),w@C,
                             BASE+slope(o),o.fusion(),*metrics(err),*metrics(res),
                             grid[np.argmax(cp)],max(cp),max(abs(cp[2:]-cp[:-2])),
                             sum(np.diff(np.sign(np.diff(cp)))!=0)])
            print(tag,i,flush=True)
    save('matched_spectra.csv','spectrum i j hot dh gap_K q pooled_excess D0 direct_Cp h_fus phi_rms phi_max H_rms H_max tmax peak max_drop2K turns',rows)
    assert len(rows)==882
    for tag in PEAKS:
        data=np.array([r[1:] for r in rows if r[0]==tag])
        print(tag,'within pooled',sum(abs(data[:,6]-COLD)<=DS))
        print(np.round(np.vstack((data[220],data.min(axis=0),data.max(axis=0))),3))
if __name__=='__main__':run()
