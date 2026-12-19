"""Spectroscopy-based sensitivity cases. Run in ordering/. See entropy_readme.md."""
from itertools import product
import numpy as np
from scipy.constants import h,c,k
from coordination import R, E, TE, TB, SREF, p, band, background, deficit, setup, Closure, write
from matched import hot_data

WEIGHT=np.array([.5,.5,-.5,-.5])
PEAKS={'V46':(19.5,30.5),'V51':(19.,31.)}
LI=[17.75,20.25]
KF=[36.75,33.]
# Units of wavelength are micrometers. Last two entries represent the pure salts.
def modes(waves,t,count=1):
    theta=h*c*1e6/(k*np.asarray(waves))
    x=theta/t
    # Zero-point contribution absorbed by the enthalpy reference.
    g=R*t*np.log(-np.expm1(-x))
    enthalpy=R*theta/np.expm1(x)
    cp=R*(.5*x/np.sinh(.5*x))**2
    return count*np.array([g,enthalpy,cp])@WEIGHT

class Spectral(Closure):
    def __init__(self,m,hot,waves,count=1):
        # Closure calls band and background with the ordering-only model.
        vib=lambda t:modes(waves,t,count)
        self.active=False
        self.waves=waves
        self.count=count
        self.shift=(vib(1176)[1]-vib(TB)[0])/TB
        dh=(vib(1360)[1]-vib(1176)[1])/184
        super().__init__(m,hot-dh,self.shift)
        self.active=True
        setup(self)

    def vib(self,t):
        return modes(self.waves,t,self.count)

    def h(self,t):
        out=super().h(t)
        if self.active:
            out[1]+=4*(self.vib(t)[1]-self.vib(1176)[1])
        return out

    def cp(self,t):
        out=super().cp(t)
        out[1]+=4*self.vib(t)[2]
        return out

    def q(self,t):
        out=super().q(t)
        if self.active:
            h0=self.vib(1176)[1]
            out[1]+=4/R*((self.vib(t)[0]-h0)/t-(self.vib(TB)[0]-h0)/TB)
        return out

    def pieces(self,t):
        g,hv,cp=self.vib(t)
        sv=(hv-g)/t
        so=-deficit(self,t)
        total=SREF+self.h(t)[1]/(4*t)-R*self.q(t)[1]/4
        return [so,sv,total,cp,self.cp(t)[1]/4]

def verify(o,hot):
    assert abs(background(o)-o.shift)<1e-6
    assert abs(band(o,1176,1360)-hot)<1e-6
    assert abs(o.h(1176)[1])<1e-7 and abs(o.q(TB)[1])<1.e-9
    assert np.max(abs(o.drive(E,TE,True)))<1e-9
    for t in [TE,TB,818.15,959,983,1007,1100,1176,1360]:
        a,b,total,cv,ct=o.pieces(t)
        assert abs(a+b-total)<1e-6
        assert 0<ct-cv<1.5*R*o.m
        dt=.01
        assert np.allclose((o.h(t+dt)-o.h(t-dt))/(2*dt),o.cp(t),atol=1.e-5)
        assert np.allclose(-R*t*t*(o.q(t+dt)-o.q(t-dt))/(2*dt),o.h(t),atol=.0003)
    # q is monotone below 1100, provided Cp stays positive. Sampled check.
    assert min(o.cp(t)[1] for t in np.linspace(TE,1360,251))>0

def check_full(o):
    from joint_test import phase_temp
    o.certify()
    grid=np.r_[np.linspace(.01,.510319538,101),np.linspace(.510319538,.99,101)[1:]]
    temps=np.array([phase_temp(o,2,x) for x in grid])
    assert np.all(np.diff(temps[:101])<0) and np.all(np.diff(temps[100:])>0)
    for X in [E,p.ANL]+[np.array(r[1:4])/100 for r in p.f.ROWS[2:]]:
        dr=np.array([o.drive(X,t,True) for t in np.linspace(TE,1100,100)])
        assert np.all(np.diff(dr,axis=0)<0)

def run():
    from joint_test import phase,phase_temp
    from coordination import slope,BASE
    hot,_=hot_data()
    classical=[]
    for tag,pair in PEAKS.items():
        for n in (1,2):
            s=n*R*(WEIGHT@np.log([*pair,LI[0],KF[0]]))
            ref=Closure(1,hot,s)
            classical.append([tag,n,s,ref.field,ref.J,band(ref,884,1083),ref.fusion()])
    write('vibration_classical.csv','case n Sclassical h_K J_K pooled_CpE Hfus',classical)
    rows=[]
    unresolved=[]
    detail=[]
    for tag,li,kf,m,n in product(PEAKS,LI,KF,[1,2],[1,2]):
        waves=[*PEAKS[tag],li,kf]
        name=f'{tag}_Li{li}_K{kf}_m{m}_n{n}'
        try:
            o=Spectral(m,hot,waves,n)
        except ValueError as e:
            unresolved.append([name,*waves,m,n,str(e)])
            continue
        verify(o,hot)
        primary=(li==LI[0] and kf==KF[0])
        if primary:
            check_full(o)
        x,obs=phase(2)
        phase_err=np.array([phase_temp(o,2,v) for v in x])-obs
        x,hobs,u=p.DATA.T
        mix=x*(1-x)*o.h(1121)[1]+p.BASE-hobs
        vals=np.array([o.cp(t)[1]/4 for t in range(775,1361)])
        turns=np.count_nonzero(np.diff(np.sign(np.diff(vals))))
        rows.append([name,int(primary),*waves,m,n,o.field,o.J,o.shift,*o.pieces(983),
                     band(o,884,1083),BASE+slope(o),band(o,800,850)-band(o,1025,1075),
                     *p.metrics(phase_err),*p.metrics(mix),sum(abs(mix)<=u),o.fusion(),
                     o.liquidus(p.ANL),turns,np.argmax(vals)+775])
        if primary:
            for t in np.arange(775.,1361.,5):
                detail.append([name,t,*o.pieces(t)])
    write('vibration_scores.csv','case primary mix_Li mix_K pure_Li pure_K m n h_K J_K shift Sord983 Svib983 Sex983 Cvib983 Cex983 pooled_CpE direct_Cp difference LiK_RMS LiK_worst H1121_RMS H1121_worst H1121_within Hfus ANL_K turns grid_max_T',rows)
    write('vibration_profiles.csv','case T Sord Svib Sex Cvib Cex',detail)
    write('vibration_unresolved.csv','case mix_Li mix_K pure_Li pure_K m n reason',unresolved)
    print('resolved, missing',len(rows),len(unresolved))

if __name__=='__main__':
    run()
