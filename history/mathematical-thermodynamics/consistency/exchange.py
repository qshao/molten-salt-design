"""Predict mixed gaseous fluoride dimers by a balanced exchange reaction.

Solomonik and Sliznev 1998, Tables 2 and 3. Harmonic cyclic ground states.
Use HF electronic energies as a sensitivity, keeping MP2 thermal factors.
"""
from functools import lru_cache
from itertools import combinations
import numpy as np
from scipy.constants import h,c,k,physical_constants,Avogadro
from vapors import R,HERE,p,read,reference,save,P0,models,p_gas,ornl,metrics

METAL=['Li','Na','K']
F=18.9984
EH=physical_constants['Hartree energy'][0]*Avogadro
PAIR=list(combinations(range(3),2))
ROWS=read(HERE/'inputs/dimers.csv')
WEIGHTS=np.array([[-.5,-.5,0,1,0,0],[-.5,0,-.5,0,1,0],[0,-.5,-.5,0,0,1]])
STOICH=np.array([[1,1,0],[1,0,1],[0,1,1]])
MASS=np.r_[p.MASS,p.MASS*2,STOICH@p.MASS]
assert [(METAL.index(r['i']),METAL.index(r['j'])) for r in ROWS]==[(0,0),(1,1),(2,2)]+PAIR

def rotor(r):
    i,j=METAL.index(r['i']),METAL.index(r['j'])
    m=np.array([p.MASS[i]-F,p.MASS[j]-F,F,F])
    a,b,ang=[float(r[x]) for x in ['r1_A','r2_A','angle_deg']]
    y=a*np.sin(np.radians(ang)/2)
    x=np.array([[-np.sqrt(a*a-y*y),0,0],[np.sqrt(b*b-y*y),0,0],[0,y,0],[0,-y,0]])
    assert np.allclose(np.linalg.norm(x[:2]-x[2],axis=1),[a,b])
    x-=m@x/m.sum()
    moment=x.T@(m[:,None]*x)
    inertia=np.eye(3)*np.trace(moment)-moment
    symmetry=4 if i==j else 2
    return m.sum(),np.sqrt(np.linalg.det(inertia)),symmetry

M,I,S=np.array([rotor(r) for r in ROWS]).T
assert np.allclose(WEIGHTS@M,0)
assert np.allclose(WEIGHTS@np.log(S),-np.log(2))
THETA=h*c*100/k*np.array([[float(r[f'nu{j}']) for j in range(1,7)] for r in ROWS])
ENERGY={key:np.array([float(r[f'E_{key}_Eh']) for r in ROWS])*EH for key in ['MP2','HF']}

@lru_cache(None)
def terms(t,level):
    # log equilibrium constant contributions. Unit factors cancel by stoichiometry.
    logq=-THETA/(2*t)-np.log(-np.expm1(-THETA/t))
    return WEIGHTS@np.column_stack((-ENERGY[level]/(R*t),1.5*np.log(M),np.log(I),-np.log(S),logq.sum(axis=1)))

@lru_cache(None)
def exchange(t,level):
    if level=='none':return np.zeros(3)
    if level=='statistical':return np.full(3,2.)
    if level=='classical':
        logq=-np.log(THETA/t)
        r=terms(t,'MP2')[:,:4].sum(axis=1)+WEIGHTS@logq.sum(axis=1)
    else:r=terms(t,level).sum(axis=1)
    return np.exp(r)

def pressure(mono,dimer,t,level):
    mixed=exchange(t,level)*np.array([np.sqrt(dimer[i]*dimer[j]) for i,j in PAIR])
    return np.r_[mono,dimer,mixed]

def transport(press):
    # Formula equivalents when vapor is quantified by collected metal atoms.
    return press[:3]+2*press[3:6]+STOICH.T@press[6:]

def run():
    ts,obs=ornl()
    s=read(HERE/'inputs/sekiguchi.csv')
    tt=np.array([float(r['T']) for r in s])
    collected=np.array([[float(v or np.nan) for v in list(r.values())[1:]] for r in s])
    inputs=[]
    levels=['none','statistical','HF','MP2','classical']
    for t in sorted([*ts,*tt,983.,970.]):
        for l,(i,j) in enumerate(PAIR):
            inputs.append([t,METAL[i]+METAL[j],*(terms(t,'MP2')[l]),
                           *(exchange(t,k)[l] for k in levels[1:])])
    save('exchange.csv','T pair electronic translation moments symmetry vibration K_statistics K_HF K_MP2 K_classical',inputs)
    results=[]
    details=[]
    for name,o in models().items():
        for level in levels:
            flux=[]
            for t,point in zip(ts,obs):
                m,d=p_gas(o,t)
                press=pressure(m,d,t,level)
                ratio=np.sqrt(MASS)@press/(np.sqrt(MASS[:4])@point)
                flux.append(np.log(ratio))
                details.append([name,level,'ORNL',t,*press,*transport(press),ratio])
            arr=[]
            for t,point in zip(tt,collected):
                m,d=p_gas(o,t)
                press=pressure(m,d,t,level)
                arr.append([m,transport(press)])
                details.append([name,level,'Sekiguchi',t,*press,*transport(press),np.nan])
            errs=np.log(np.array(arr)/collected[:,None,:]).transpose(1,0,2)
            score=[metrics(v[np.isfinite(v)]) for v in errs]
            results.append([name,level,*metrics(flux),*score[0],*score[1]])
    save('transport.csv','model level source T LiF NaF KF Li2F2 Na2F2 K2F2 LiNaF2 LiKF2 NaKF2 Li_total Na_total K_total flux_ratio',details)
    save('transport_errors.csv','model level ORNL_rms ORNL_max monomer_rms monomer_max total_rms total_max',results)
    for r in inputs:
        if r[0]==1000:print(r[1],np.round(r[2:],3))
    for row in results[:5]:print(row[1],np.round(row[2:],3))
    for row in details[15:20]:print(row[2],np.round(row[3:],4))
if __name__=='__main__':run()
