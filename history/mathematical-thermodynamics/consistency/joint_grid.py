"""Correlated input stress test on the two measured enthalpy levels.

Run with --size 21 for the full grid or --size 3 for corner checks.
Input offsets span the working scales. Grid fractions have no probabilistic meaning.
"""
import argparse
import csv
import io
from contextlib import redirect_stdout
from pathlib import Path
import time
import numpy as np
from vapors import OUT,HERE,p,R,E,TE,logs,read,metrics
from vibration import Spectral,Closure,modes,PEAKS,LI,KF,setup,band
from coordination import slope,BASE,TB,Joint
from joint_test import phase,phase_temp
from activity_audit import LOW,HIGH,cp_l

DATA=read(HERE.parent/'ordering'/'matched_hot.csv')
CENTER=np.array([float(r['H_linear']) for r in DATA])
SCALE=np.array([float(r['independent_scale']) for r in DATA])
HREF=-18670.5/4
PHASE_X,PHASE_T=phase(2)
GRID_X=np.r_[np.linspace(.01,.510319538,101),np.linspace(.510319538,.99,101)[1:]]
GRID_T=np.arange(775.,1361.)
BATCH=[E,p.ANL]+[np.array(r[1:4])/100 for r in p.f.ROWS[2:]]
LABELS=['inverse','closed1','closed2']+[f'{tag}_{m}_{n}' for tag in PEAKS for m,n in [(1,1),(1,2),(2,1),(2,2)]]
HEADER='name i j z1176 z1360 H1176 H1360 hot dh state h J h_fus phi_rms phi_max H_rms H_max H_in direct_Cp pooled_excess window_diff tmax turns min_CpE max_drop2K ANL_K db_rms db_max act_rms983 act_max983 delta_cp_rms delta_cp_max cp_anl_rms cp_anl_max'.split()

class Offset:
    def h(self,t):
        out=super().h(t)
        out[1]+=4*self.delta
        return out
    def q(self,t):
        out=super().q(t)
        out[1]+=4*self.delta/R*(1/t-1/TB)
        return out

class Power(Offset,Joint):
    def __init__(self,hot,dh):
        self.delta=dh
        super().__init__('variance',hot=4*hot)
        self.field=self.J=np.nan

class Vibrational(Offset,Spectral):
    def __init__(self,m,hot,waves,n,dh):
        self.active=False
        self.delta=0.
        self.waves=waves
        self.count=n
        self.shift=(self.vib(1176)[1]-self.vib(TB)[0]-dh)/TB
        change=(self.vib(1360)[1]-self.vib(1176)[1])/184
        Closure.__init__(self,m,hot-change,self.shift)
        self.active=True
        self.delta=dh
        setup(self)

def build(name,hot,dh):
    if name=='inverse':
        return Power(hot,dh)
    if name.startswith('closed'):
        return Vibrational(int(name[-1]),hot,[*PEAKS['V46'],LI[0],KF[0]],0,dh)
    tag,m,n=name.split('_')
    return Vibrational(int(m),hot,[*PEAKS[tag],LI[0],KF[0]],int(n),dh)

def test_point(index,name,hot,dh):
    try:
        o=build(name,hot,dh)
    except ValueError as e:
        # Only accept the explicit bounded multistart failure from Closure.
        if not e.args or not isinstance(e.args[0],tuple) or len(e.args[0])!=4:
            raise
        return index+['no_unique_root']+['']*(len(HEADER)-11)
    assert abs(o.h(1176)[1]/4-dh)<1.e-6 and abs(o.q(TB)[1])<1.e-9
    assert abs(band(o,1176,1360)-hot)<1.e-6
    assert np.max(abs(o.drive(E,TE,True)))<1.e-9
    for t in (TE,TB,983.,1176.,1360.):
        dt=.002
        assert np.allclose((o.h(t+dt)-o.h(t-dt))/(2*dt),o.cp(t),atol=1.e-5)
        assert np.allclose(-R*t*t*(o.q(t+dt)-o.q(t-dt))/(2*dt),o.h(t),atol=.0003)
    # Grid shape diagnostics with refined sampling of a possible narrow feature.
    temp=np.r_[np.linspace(TE,775,12,endpoint=False),GRID_T]
    if 775<o.J<1360:
        temp=np.unique(np.r_[temp,np.clip(o.J+np.linspace(-3,3,25),775,1360)])
    cp=np.array([o.cp(t)[1]/4 for t in temp])
    if min(cp)<=0:
        return index+['nonpositive_increment']+['']*(len(HEADER)-11)
    cp=cp[temp>=775]
    temp=temp[temp>=775]
    turns=sum(np.diff(np.sign(np.diff(cp)))!=0)
    step=max(abs(np.interp(temp[:-1]+2,temp,cp)-cp[:-1]))
    # The previous rational composition test checks all corners of the
    # bounded coefficient interval, conditional on monotone enthalpy.
    with redirect_stdout(io.StringIO()):
        o.certify()
    branch=np.array([phase_temp(o,2,x) for x in GRID_X])
    assert np.all(np.diff(branch[:101])<0) and np.all(np.diff(branch[100:])>0)
    for x in BATCH:
        dr=np.array([o.drive(x,t,True) for t in np.linspace(TE,1100,100)])
        assert np.all(np.diff(dr,axis=0)<0)
    err=np.array([phase_temp(o,2,x) for x in PHASE_X])-PHASE_T
    k,h,u=p.DATA.T
    res=k*(1-k)*o.h(1121)[1]+p.BASE-h
    loga=logs(o,983)[1]
    gap=np.maximum(0,np.maximum(np.log(LOW)-loga,loga-np.log(HIGH)))
    def cp_mix(t):
        return E@p.CP_PURE+p.PAIRS@o.cp(t)
    delta=[cp_mix(t)-cp_l(t) for t in np.arange(740.,1101.,10)]
    anl=np.array([cp_mix(t)/(E@p.MASS) for t in 273.15+np.arange(500,701,50)])-[1.63,1.64,1.65,1.64,1.66]
    return index+['ok',o.field,o.J,o.fusion(),*metrics(err),*metrics(res),sum(abs(res)<=u),
                  BASE+slope(o),band(o,884,1083),band(o,800,850)-band(o,1025,1075),
                  temp[np.argmax(cp)],turns,min(cp),step,o.liquidus(p.ANL),
                  *p.scores(o)[1],*metrics(gap),*metrics(delta),*metrics(anl)]

def run(size,out,labels=LABELS):
    assert size>=3 and size%2==1
    start=time.monotonic()
    prior=read(out) if out.exists() else []
    done={(r['name'],int(r['i']),int(r['j'])) for r in prior}
    assert len(done)==len(prior)
    grid=np.linspace(-1,1,size)
    for row in prior:
        assert np.isclose(float(row['z1176']),grid[int(row['i'])])
        assert np.isclose(float(row['z1360']),grid[int(row['j'])])
    with open(out,'a',newline='') as f:
        writer=csv.writer(f)
        if not prior:writer.writerow(HEADER)
        for i,a in enumerate(grid):
            for j,b in enumerate(grid):
                # Center all models on the earlier binary enthalpy.
                # Apply deviations from the observed central values jointly.
                h1,h2=CENTER+SCALE*[a,b]
                hot=(h2-h1)/184
                dh=h1-CENTER[0]
                for name in labels:
                    if (name,i,j) in done:continue
                    row=test_point([name,i,j,a,b,h1,h2,hot,dh],name,hot,dh)
                    assert len(row)==len(HEADER)
                    writer.writerow(row)
                    f.flush()
                print(f'{i},{j} of {size} x {size} at {time.monotonic()-start:.1f} s',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--size',type=int,default=21)
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    run(args.size,args.out or OUT/f'joint_{args.size}.csv')
