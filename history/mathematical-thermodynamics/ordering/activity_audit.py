"""FLiNaK vapor activity ranges, reference states and integral consistency."""
import csv
import numpy as np
from scipy.integrate import quad
from vibration import Spectral
from coordination import R,E,TE,p,OUT,write,Joint,Cooperative,setup

LOW=np.array([.135,.490,.090])
HIGH=np.array([.174,.830,.139])
SPECIES=['LiF','NaF','KF']
# NIST WebBook solid Cp coefficients LiF, NaF, KF to 900, KF above 900.
SH=np.array([[41.75837,18.71110,.693674,-.992621,-.487055],
             [53.00220,-5.95215,12.56350,.378227,-.489113],
             [46.53612,13.96661,-2.385212,2.844677,-.140770],
             [-254.3834,474.8003,-246.4832,43.88472,43.509]])
def cp_s(t):
    u=t/1000
    return E@(SH[[0,1,2 if t<=900 else 3]]@[1,u,u*u,u**3,u**-2])

def cp_l(t):
    return 69.822+.000679*t+2137152/t**2

def models():
    with open(OUT/'matched_hot.csv') as f:
        hot=np.diff([float(r['H_linear']) for r in csv.DictReader(f)])[0]/184
    cases={}
    with open(OUT/'coordination_scores.csv') as f:
        for r in csv.DictReader(f):
            if r['case']=='inverse_square':
                o=Joint('variance',hot=4*hot)
            else:
                o=Cooperative.__new__(Cooperative)
                o.m,o.field,o.J=[float(r[k]) for k in ['m','h_K','J_K']]
                o.na=8.34
                o.kind='cooperative'
                setup(o)
            cases[r['case']]=o
    with open(OUT/'vibration_scores.csv') as f:
        for r in csv.DictReader(f):
            if r['primary']=='1':
                waves=[float(r[k]) for k in ['mix_Li','mix_K','pure_Li','pure_K']]
                cases[r['case']]=Spectral(int(r['m']),hot,waves,int(r['n']))
    return cases

def logs(o,t):
    solid=p.f.chemical(E,t,0,o.B)+p.partial_pair(E)@o.q(t)
    return np.array([solid,solid-p.f.fusion(t)/(R*t)])

def integrate(t,func):
    return quad(lambda s: func(s)*(1/s-1/t),TE,t,points=[900.] if t>900 else [],
                epsabs=1.e-10,epsrel=1.e-10)[0]

def audit():
    cases=models()
    temps=np.linspace(959,1007,49)
    detail=[]
    scores=[]
    for case,o in cases.items():
        assert np.max(abs(p.f.solid(logs(o,TE)[0],TE)))<1e-9
        grid=np.array([logs(o,t) for t in temps])
        for j,ref in enumerate(['solid','liquid']):
            lo,hi=np.exp(grid[:,j].min(axis=0)),np.exp(grid[:,j].max(axis=0))
            gaps=np.maximum(0,np.maximum(np.log(lo/HIGH),np.log(LOW/hi)))
            scores.append([case,ref,*p.metrics(gaps),*np.exp(gaps)])
            for i,s in enumerate(SPECIES):
                detail.append([case,ref,s,lo[i],hi[i],LOW[i],HIGH[i],gaps[i],np.exp(gaps[i])])
    write('activity_bands.csv','case standard species model_min model_max reported_min reported_max log_gap min_factor',detail)
    write('activity_errors.csv','case standard RMS_log_gap max_log_gap Li_factor Na_factor K_factor',scores)
    # Solid solution correction at TE under the inherited solid model.
    u=np.exp(-18895/R/TE)
    v=(1-u)*np.exp(-24770/R/TE)
    kf=E[2]/(1-v)
    na=(E[1]-kf*v)/(1-u)
    hcorr=na*u*18895+kf*v*24770
    l0=E@np.log([1,1-u,1-v])
    base=cases['inverse_square']
    assert abs(E@logs(base,TE)[0]-l0)<1e-10
    rows=[]
    for t in temps:
        w=1/TE-1/t
        alpha=(np.log(t/TE)+TE/t-1)/w
        cpmean=integrate(t,lambda s:cp_l(s)-cp_s(s))/w
        # Verify integral using the actual temperature derivatives of the
        # baseline, so reference polynomials never get mixed inside the test.
        def dcp0(s):
            pure=2*p.f.fusion(s)-p.f.fusion(s+.1)-p.f.fusion(s-.1)
            return E@pure*s/.01+p.PAIRS@base.cp(s)
        avg=quad(lambda s:dcp0(s)*(1/s-1/t),TE,t,epsabs=1.e-4)[0]/w
        expected=l0-(base.fusion()+hcorr+avg)*w/R
        assert abs(expected-E@logs(base,t)[0])<2.e-7
        for label,start,hmix in [('solid_solution',l0,hcorr),('pure_approx',0.,0.)]:
            eq=start-w*(18051+hmix+cpmean)/R
            for ref,shift in [('solid',0.),('liquid',E@p.f.fusion(t)/(R*t))]:
                upper=E@np.log(HIGH)+shift
                lower=E@np.log(LOW)+shift
                required=R*(start-upper)/w
                rows.append([label,ref,t,lower,upper,eq,required,(required-18051-hmix)/alpha,
                             cpmean/alpha,required-hmix-cpmean,np.exp(eq-upper),
                             np.exp(eq-upper-.10*18051*w/R),np.exp(E@logs(base,t)[0]-upper)])
    write('activity_cycle.csv','anchor standard T min_log max_log expected_log required_mean_H min_Cp_diff assessed_Cp_diff min_fusion factor factor_plus10pct_fusion baseline_factor',rows)
    print('tested models',len(cases),'anchor',l0,hcorr)
    for r in rows:
        if r[0]=='solid_solution' and r[2] in [959,983,1007]:print(r)
    assert min(r[-1] for r in detail)>1.
    return cases
if __name__=='__main__':
    audit()
