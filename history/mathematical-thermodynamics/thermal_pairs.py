"""Binary thermal reference test. Run python thermal_pairs.py with NumPy/SciPy/SymPy.

Input provenance and assumptions are in thermal_pairs.tex. All energies in J/mol.
The short-range state variables are effective thermal modes, not ionic species.
"""
from itertools import product
import csv
import numpy as np
from scipy.optimize import brentq, root
from scipy.special import expit
import sympy as sp
import flinak_bounds as f
from flinak_heat import ANL, reference_heat, rational, rat

R, TE, E = f.R, f.TE, f.E
# Beilmann dissertation Table 5.1. Composition x(KF), Hmix at 1121 K, error.
DATA = np.array([
    [.4771, -4110, 808], [.5609, -4350, 800], [.4420, -4200, 805],
    [.6542, -3950, 814], [.1901, -2410, 867], [.2669, -3660, 823],
    [.8028, -3340, 836], [.3415, -3940, 814], [.9029, -2950, 850]])
# Same dissertation Eqs. 3.9 and 3.6. Pair order Li-Na, Li-K throughout.
CAP = np.array([8.34, 30.63])
ERR = np.array([1.27, 4.31])
L = np.array([1230., 884.])
U = np.array([1470., 1083.])
TH = np.array([1360., 1121.])
CP_PURE = np.array([64.183, 72.989, 71.965])
MASS = np.array([25.938, 41.988, 58.0967])  # g/mol
TB = np.array([922.060498, 764.976822])  # previous binary calculations
HK = DATA[:, 0]
WEIGHT = HK*(1-HK)
BASE = WEIGHT*(-19251-1205*HK+4732*HK**2)
Z = WEIGHT/DATA[:, 2]
OFFSET = (Z @ ((DATA[:, 1]-BASE)/DATA[:, 2]))/(Z@Z)
SCALE = 1/np.linalg.norm(Z)
PAIRS = E[0]*E[1:]

def metrics(delta):
    return np.sqrt(np.mean(delta**2)), np.max(np.abs(delta))

def export(name, columns, rows):
    with (f.OUT/name).open('w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(columns.split())
        writer.writerows(rows)

def calibrate():
    # Leave one calorimetry point out. Errors are scales, not independent SDs.
    diff = (DATA[:, 1]-BASE)/DATA[:, 2]
    loo = ((Z@diff)-Z*diff)/((Z@Z)-Z**2)
    pred = BASE+WEIGHT*loo
    export('pair_calorimetry.csv','xKF H1121 error prior leave_one_out',
           np.c_[DATA, BASE, pred])
    for key,model in [('prior',BASE),('LOO',pred),('all',BASE+WEIGHT*OFFSET)]:
        print(key,metrics(model-DATA[:,1]),'within error',
              sum(abs(model-DATA[:,1])<=DATA[:,2]))
    print('offset and nominal scale', OFFSET, SCALE)
    # At x=1/2, pair partition relative to random 50:50 pair probabilities.
    # Match equimolar H at 1121 and the 1987 excess G at Tb.
    Hb = (-18670.5+OFFSET)/4
    Gb = (-18670.5+2.948*TB[1])/4
    rows=[]
    for z in range(1,13):
        def residual(c):
            h,s = c
            def g(T):
                return -z/2*R*T*(np.logaddexp(0,(s-h/T)/R)-np.log(2))
            return [z/2*h*expit((s-h/TH[1])/R)-Hb,g(TB[1])-Gb]
        fit = root(residual,[-18000/z,-5/z])
        assert fit.success and np.max(np.abs(fit.fun))<1e-6
        h,s = fit.x
        def H(T):
            return z/2*h*expit((s-h/T)/R)
        rows.append([z,h,s,(H(U[1])-H(L[1]))/(U[1]-L[1])])
    print('largest pair-only mean Cp', max(r[-1] for r in rows))
    export('pair_only.csv','effective_z delta_H delta_S mean_excess_Cp',rows)

def partial_pair(X):
    li,na,k = X
    return np.array([[na,k],[li,0],[0,li]])-li*np.array([na,k])

class Thermal:
    """Reduced excess Gibbs increment q per x(LiF)x(partner).

    Each binary's enthalpy at TH and Gibbs energy at TB supply the two
    integration constants. The mode model uses equal statistical weights.
    """
    def __init__(self,kind='constant',cap=CAP,offset=OFFSET,m=3,branch=(0,0)):
        self.kind=kind
        self.gap=np.zeros(2)
        self.m=m
        self.cap=np.array(cap)
        self.offset=np.array([0.,offset])
        if kind=='modes':
            def fit(i):
                def excess(D):
                    return (2*m*D*(np.tanh(D/(2*R*L[i]))-np.tanh(D/(2*R*U[i])))
                            /(U[i]-L[i])-self.cap[i])
                mid=2.4*R*(L[i]+U[i])/2
                assert excess(mid)>0
                return brentq(excess,*[(0,mid),(mid,200000)][branch[i]])
            self.gap=np.array([fit(i) for i in range(2)])
        self.a=self.offset-self.thermal_h(TH)
        self.B=f.B-np.linalg.solve(f.terms(E)[:,2:5],partial_pair(E)@self.q(TE))

    def thermal_h(self,T):
        if self.kind=='constant':
            return self.cap*T
        return -2*self.m*self.gap*np.tanh(self.gap/(2*R*T))

    def h(self,T):
        return self.a+self.thermal_h(T)

    def cp(self,T):
        if self.kind=='constant':
            return self.cap
        u=self.gap/(2*R*T)
        return 4*self.m*R*(u/np.cosh(u))**2

    def primitive(self,T):
        if self.kind=='constant':
            return -self.cap*np.log(T)/R
        u=self.gap/(2*R*T)
        return -4*self.m*(np.logaddexp(u,-u)-np.log(2))

    def q(self,T):
        return self.primitive(T)-self.primitive(TB)+self.a/R*(1/T-1/TB)

    def drive(self,X,T,anchor):
        mu=f.chemical(X,T,0,self.B if anchor else None)+partial_pair(X)@self.q(T)
        return f.solid(mu,T)

    def liquidus(self,X,anchor=True):
        def residual(T):
            return max(self.drive(X,T,anchor))
        t=brentq(residual,680,1100)
        assert residual(t-.01)>0>residual(t+.01)
        return t

    def eutectic(self):
        def resid(v):
            a,b,t=v
            return self.drive([a,b,1-a-b],t,False)
        r=root(resid,[*E[:2],TE])
        assert r.success and max(abs(r.fun))<1e-7
        return r.x

    def fusion(self):
        # At the fixed assessed coexistence the solid fractions are unchanged.
        return reference_heat()+PAIRS@self.h(TE)

    def checks(self):
        assert np.max(abs(self.drive(E,TE,True)))<1e-12
        assert np.max(abs(self.q(TB)))<1e-12
        assert np.max(abs(self.h(TH)-self.offset))<1e-8
        assert np.max(abs((self.h(U)-self.h(L))/(U-L)-self.cap))<1e-8
        for t in [TE,900.,1100.,1360.]:
            dt=.01
            assert np.allclose(-R*t*t*(self.q(t+dt)-self.q(t-dt))/(2*dt),
                               self.h(t),rtol=1e-6,atol=.001)
            assert np.allclose((self.h(t+dt)-self.h(t-dt))/(2*dt),self.cp(t))
        for X in [E,ANL]+[np.array(r[1:4])/100 for r in f.ROWS[2:]]:
            assert np.allclose(X@partial_pair(X), X[0]*X[1:])
            for anchor in (False,True):
                T=self.liquidus(X,anchor)
                # Screen for a second crossing or reversal on each solid branch.
                dr=np.array([self.drive(X,t,anchor) for t in np.linspace(TE,1100,60)])
                assert np.all(np.diff(dr,axis=0)<0) and T>=TE-1.e-7

    def certify(self):
        # dq/dT=-h/(RT^2), and dh/dT>=0. Endpoints and at most one
        # stationary point give the range. Pad out to coarse rational limits.
        box=[]
        for i in range(2):
            grid=[TE,1100.]
            if self.h(TE)[i]*self.h(1100.)[i]<0:
                grid.append(brentq(lambda t:self.h(t)[i],TE,1100.))
            vals=[self.q(t)[i] for t in grid]
            box.append(((np.floor(min(vals)*100)-1)/100,(np.ceil(max(vals)*100)+1)/100))
        # Include both anchored and unanchored cases. First part of chemical
        # potential is linear in composition and drops out of the Hessian.
        patches=[]
        Hh=sp.hessian(rational(f.h),(f.x,f.y))
        Hs=sp.hessian(rational(f.s),(f.x,f.y))
        Hb=sp.hessian(sum(g*rat(c) for g,c in zip(f.features[2:5],self.B)),(f.x,f.y))
        for T,u,v,anchor in product([TE,1100.],*box,[0,1]):
            H=Hh/(rat(T)*rat(R))-Hs/rat(R)+anchor*Hb
            H+=sp.hessian(f.x*(f.y*rat(u)+f.z*rat(v)),(f.x,f.y))
            patches.append(f.positive_patches(H))
        print('positive Hessians, rational box',box,'corners',len(patches))

def scores(model,anchor=True):
    vals=np.array([model.liquidus(np.array([l,n,k])/100,anchor)
                   for _,l,n,k,_ in f.ROWS[2:]])
    return vals,metrics(vals-np.array([r[-1] for r in f.ROWS[2:]]))

def run():
    calibrate()
    prior=Thermal(cap=np.zeros(2),offset=0)
    flat=Thermal()
    cases={'prior':prior,'constant':flat,'no_offset':Thermal(offset=0)}
    for i,j in product([0,1],repeat=2):
        cases['mode_'+'LH'[i]+'LH'[j]]=Thermal('modes',branch=(i,j))
    summary=[]
    detailed=[]
    for name,model in cases.items():
        model.checks()
        model.certify()
        values,(rms,worst)=scores(model)
        free,(rms0,worst0)=scores(model,False)
        eut=model.eutectic()
        row=[name,*model.gap,*model.B,*eut,model.fusion(),rms,worst,
             model.liquidus(ANL),rms0,worst0,model.liquidus(ANL,False)]
        print(name,np.round(row[1:],4))
        summary.append(row)
        for r,t,t0 in zip(f.ROWS[2:],values,free):
            detailed.append([name,*r,t,t0])
    export('pair_summary.csv','model gap_LiNa gap_LiK B0 B1 B2 free_xLi free_xNa free_T_K Hfus_Jmol rms_K max_K ANL_K free_rms_K free_max_K free_ANL_K',summary)
    export('pair_liquidus.csv','model group Li_pct Na_pct K_pct database_K anchored_K free_K',detailed)
    export('pair_enthalpy.csv','model T_K equimolar_LiK_Hmix_Jmol',
           [[name,t,(v.h(t)[1]-18670.5)/4] for name,v in cases.items() for t in [1121.,1176.,1360.]])
    temps=273.15+np.arange(500,701,50)
    table=[]
    for T,cp,sd in zip(temps,[1.63,1.64,1.65,1.64,1.66],[.008,.008,.008,.005,.005]):
        ref=69.822+.000679*T+2137152/T**2
        table.append([T,cp,sd,ref/(E@MASS),*[(E@CP_PURE+PAIRS@v.cp(T))/(E@MASS) for v in cases.values()]])
    export('pair_cp.csv','T_K ANL_J_gK sd assessment '+' '.join(cases),table)
    print('Cp',np.round(table,4))
    # Compare all lithium binary model variants on a common grid.
    # This measures departure from the 1987 reference, not experimental error.
    binary=[]
    for j in [1,2]:
        for li in np.arange(1,10)/10:
            X=np.zeros(3)
            X[0],X[j]=li,1-li
            pred=[]
            for model in cases.values():
                def drive(T):
                    return max(model.drive(X,T,False)[[0,j]])
                pred.append(brentq(drive,680,1300))
            binary.append([f.NAMES[j],li,*pred])
    export('pair_binary.csv','partner LiF_fraction '+' '.join(cases),binary)
    for j in [1,2]:
        val=np.array([r[2:] for r in binary if r[0]==f.NAMES[j]])
        print('binary departure',j,np.max(abs(val-val[:,0,None]),axis=0))
    for name,model in cases.items():
        print('Cp RMS/max vs ANL',name,metrics(np.array(table)[:,4+list(cases).index(name)]-np.array(table)[:,1]))
    sensitivity=[]
    for i,j,k in product([-1,1],repeat=3):
        m=Thermal(cap=CAP+ERR*[i,j],offset=OFFSET+SCALE*k)
        sensitivity.append([i,j,k,m.fusion(),*scores(m)[1],m.liquidus(ANL)])
    export('pair_sensitivity.csv','LiNa_sign LiK_sign offset_sign fusion rms max ANL_K',sensitivity)
    print('sensitivity',np.min(sensitivity,axis=0),np.max(sensitivity,axis=0))
    print('heat shifts',PAIRS*flat.h(TE))
    for m in [2.5,3,4]:
        print('m',m,'fusion',Thermal('modes',m=m).fusion())

if __name__=='__main__':
    run()
