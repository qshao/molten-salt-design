"""Convex lower bounds for equilibrium vapor measurements at fixed bulk G.

All activities are on a JANAF solid reference, including above melting.
The bulk value is integrated on this same crystal scale. No liquid activity
coefficient model is used. Positive sums of omitted gases can only add flux.
"""
import numpy as np
from scipy.optimize import minimize,linprog
from scipy.special import logsumexp,softmax
from exchange import MASS,STOICH,pressure,exchange
from vapors import E,TE,COND,R,ornl,read,HERE,save,g,reference,P0
from bounds import anchors,weighted,cp_l,integrate
from methods import HEATS,SETS,MASS as MOLWT

NU=np.vstack((np.eye(3),2*np.eye(3),STOICH))
LEVELS=['monomer','none','statistical','HF','MP2','classical']
STRESS=[('central','assessment','assessment'),('low','ANL2021','Powers'),
        ('high','MDSC_high','plus10'),('DSC','DSC','assessment'),
        ('MDSC','MDSC','assessment')]

def bulk(t,method='assessment',latent='assessment'):
    # Integrate with JANAF Gibbs and enthalpy for the solids directly, as
    # crystal polynomial extensions can differ for stable and metastable states.
    a,b=anchors()
    w=1/TE-1/t
    cp=SETS[method]
    q=integrate(t,cp_l if cp is None else lambda u:cp*MOLWT)
    c0=np.array([g(no,TE) for no in COND])
    c=np.array([g(no,t) for no in COND])
    h0=c0-TE*np.array([(g(no,TE+.01)-g(no,TE-.01))/.02 for no in COND])
    correction=E@(c/t-c0/TE+h0*w)
    L=a-((HEATS[latent]+b)*w+q+correction)/R
    cap=np.minimum(0,np.array([g(no,t,True)-g(no,t) for no in COND])/(R*t))
    return L,cap

def coefficients(t,level):
    a,k=reference(t,'solid')
    if level=='monomer':return np.r_[a,np.zeros(6)]
    return pressure(a,k*a*a/P0,t,level)

def vertices(L,cap):
    # Every feasible point is a convex combination of these three vertices.
    assert L<E@cap
    return cap[None,:]+np.diag((L-E@cap)/E)

def convex_min(A,L,cap):
    """min_y max_j log(sum_k A[j,k] exp(nu_k.y)) on the triangle.

    Primal feasible upper bound and a lower bound via the supporting
    planes of each log-sum-exp and an LP on barycentric coordinates.
    """
    V=vertices(L,cap)
    with np.errstate(divide='ignore'):
        C=np.log(np.atleast_2d(A))
    assert np.all(np.isfinite(C).any(axis=1))
    def val(z):
        return logsumexp(C+NU@z,axis=1)
    def grad(z):
        return softmax(C+NU@z,axis=1)@NU
    n=len(C)
    z0=V.mean(axis=0)
    res=minimize(lambda u:u[-1],np.r_[z0,max(val(z0))],jac=lambda u:np.array([0.,0.,0.,1.]),
                bounds=[(None,a) for a in cap]+[(None,None)],method='SLSQP',
                constraints=[{'type':'eq','fun':lambda u:E@u[:3]-L,
                              'jac':lambda u:np.r_[E,0.]},
                             {'type':'ineq','fun':lambda u:u[-1]-val(u[:3]),
                              'jac':lambda u:np.c_[-grad(u[:3]),np.ones(n)]}],
                options={'ftol':1.e-13,'maxiter':500})
    # Project onto the triangle before generating the independent certificate.
    prob=np.maximum(0,(cap-res.x[:3])*E/(E@cap-L))
    y=(prob/prob.sum())@V
    upper=max(val(y))
    planes=val(y)[:,None]+grad(y)@(V-y).T
    # Any convex combination of the rows gives a global lower bound by
    # taking the smallest value at the vertices. Maximize that bound.
    lp=linprog(np.r_[np.zeros(n),-1],A_ub=np.c_[-planes.T,np.ones(3)],b_ub=np.zeros(3),
               A_eq=[np.r_[np.ones(n),0.]],b_eq=[1.],bounds=[(0,1)]*n+[(None,None)])
    assert lp.success
    weights=np.maximum(lp.x[:-1],0)
    weights/=sum(weights)
    lower=min(weights@planes)
    assert -1.e-10<=upper-lower<1.e-5,(lower,upper,res.message)
    assert max(y-cap)<1.e-10 and abs(E@y-L)<1.e-10
    return np.exp(lower),np.exp(upper),y,weights

def data():
    for t,point in zip(*ornl()):
        yield 'effusion',t,(np.sqrt(MASS)/(np.sqrt(MASS[:4])@point))[None,:]
    for row in read(HERE/'inputs/sekiguchi.csv'):
        pt=np.array([float(v or np.nan) for v in list(row.values())[1:]])
        idx=np.isfinite(pt)
        yield 'transport',float(row['T']),NU.T[idx]/pt[idx,None]

def run():
    report=[]
    for src,t,W in data():
        for label,method,latent in STRESS:
            L,cap=bulk(t,method,latent)
            for level in LEVELS:
                A=W*coefficients(t,level)
                lo,hi,y,weights=convex_min(A,L,cap)
                # For a scalar observation the upper extremum is a vertex.
                top=max((A@np.exp(NU@vertices(L,cap).T))[0]) if src=='effusion' else np.nan
                report.append([src,t,label,level,L,*cap,lo,hi,top,*y,*np.pad(weights,(0,3-len(weights)))])
                if label=='central' and level in ['monomer','none','statistical','MP2']:
                    print(src,t,level,round(lo,3),round(top,3),np.round(y,2))
        print('L vs Shomate',bulk(t)[0],weighted(t))
    save('envelope.csv','source T heat level L capLi capNa capK min_lower min_upper scalar_max yLi yNa yK dual1 dual2 dual3',report)
    print('high',[(r[1],round(r[8],3)) for r in report if r[2]=='high' and r[3]=='MP2'])
if __name__=='__main__':run()
