"""Condition the FLiNaK stability study on the assessed heat of fusion.
Run with python flinak_heat.py in the same directory as flinak_bounds.py.
"""
import csv
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq, linprog
import sympy as sp
import flinak_bounds as f

x,y=f.x,f.y
TE,TH,R=f.TE,f.TEND,f.R
E=f.E
TARGET=18051.0  # Schorne-Pinto et al. (2024), doi:10.1021/acsaem.4c00321
N=4
ZERO=np.zeros(3)

def reference_heat():
    u=np.exp(-18895/(R*TE))
    v=(1-u)*np.exp(-24770/(R*TE))
    kf=E[2]/(1-v)
    na=(E[1]-kf*v)/(1-u)
    assert min(kf,na,1-kf-na)>0
    hf=(np.array([14518.,10847.,13763.])-TE**2*np.array([.008709,.004950,.007211])
        + TE*np.array([21.494,23.978,20.962])-2*np.array([265000.,107000.,0.])/TE)
    return E@(hf+f.terms(E)[:,0])-kf*v*24770-na*u*18895

DH=TARGET-reference_heat()
def rat(a):
    return sp.Rational(str(a))

@lru_cache(None)
def shape(n):
    e=[rat(v) for v in E]
    return f.p*(1-y)**n/(sp.prod(e)*(1-e[1])**n)

@lru_cache(None)
def partial_shape(n):
    g=shape(n)
    mu=sp.ones(3,1)*g+sp.Matrix([[1-x,-y],[-x,1-y],[-x,-y]])*sp.Matrix([g.diff(x),g.diff(y)])
    return sp.lambdify((x,y),mu,'numpy',cse=True)

def drive_fn(X,n=N):
    # Terms of the dimensionless liquid chemical potential independent of lambda.
    m=f.terms(X)
    dh=np.zeros(3) if n is None else DH*partial_shape(n)(*X[:2]).ravel()
    const=np.log(X)+m@f.coeff(TE,0,f.B)-m[:,0]/(R*TE)-dh/(R*TE)
    def mu(T):
        return const+(m[:,0]+dh+f.fusion(T))/(R*T)
    return mu,m[:,5:]

def liquidus(X,lam=ZERO,n=N):
    mu,A=drive_fn(X,n)
    def drive(T):
        return f.solid(mu(T)+A@lam,T)
    if np.allclose(X,E,rtol=0,atol=1e-12):
        assert np.max(abs(drive(TE)))<1.e-12
        return TE,'all'
    T=brentq(lambda t:max(drive(t)),TE,TH)
    return T,f.NAMES[np.argmax(drive(T))]

def rational(expr):
    return expr.xreplace({v:rat(v) for v in expr.atoms(sp.Float)})

@lru_cache(None)
def hess(T,n):
    g=rational(f.h)/(rat(R)*rat(T))-rational(f.s)/rat(R)
    g+=sum(term*rat(c) for term,c in zip(f.features[2:5],f.B))
    if n is not None:
        g+=rat(DH)/rat(R)*(1/rat(T)-1/rat(TE))*shape(n)
    return sp.hessian(g,(x,y))
MODES=[sp.hessian(g,(x,y)) for g in f.features[5:]]

def certify(lam,n=N):
    H=sum((rat(c)*m for m,c in zip(MODES,lam)),sp.zeros(2))
    return [f.positive_patches(hess(T,n)+H) for T in (TE,TH)]

def check_family():
    print('baseline and target',reference_heat(),TARGET)
    for n in range(8):
        w=partial_shape(n)(*E[:2]).ravel()
        assert abs(E@w-1)<1e-12
        # Check the heat shift by finite differences of G/T in reciprocal T.
        def change(T):
            return DH*(1-T/TE)*float(shape(n).subs({x:E[0],y:E[1]}))
        assert abs(reference_heat()-TE*(change(TE+.01)-change(TE-.01))/.02-TARGET)<1e-6
        for v in [x,y,1-x-y]:
            assert sp.cancel(shape(n)/v).is_polynomial(x,y)
        print('n',n,'partial shifts',np.round(w*DH,2))
        if 1<=n<=N:
            print('certificate',certify(ZERO,n))
        else:
            # Exhibit instability with a rational composition found by grid search.
            mat=hess(TH,n)+sp.hessian(sum(t*sp.log(t) for t in f.q),(x,y))
            H=sp.lambdify((x,y),mat,'numpy',cse=True)
            i,j=np.tril_indices(98)
            a,b=(i-j+1)/100,(j+1)/100
            ev=np.linalg.eigvalsh(H(a,b).transpose(2,0,1))[:,0]
            k=ev.argmin()
            assert mat.subs({x:rat(a[k]),y:rat(b[k])}).det()<0
            print('unstable',a[k],b[k],ev[k])

def outer_polytope(n=N,den=50,directions=32,assay=False):
    """Necessary linear tests for convexity. Intersect in 3D via polar dual hull."""
    from scipy.spatial import ConvexHull
    i,j=np.tril_indices(den-3)
    a,b=(i-j+1)/den,(j+1)/den
    def components(H):
        fn=sp.lambdify((x,y),(H[0,0],H[0,1],H[1,1]),'numpy',cse=True)
        return np.array([v+np.zeros_like(a) for v in fn(a,b)])
    ideal=np.array([1/a+1/(1-a-b),1/(1-a-b),1/b+1/(1-a-b)])
    v=np.arange(directions)*np.pi/directions
    V=np.c_[np.cos(v)**2,np.sin(2*v),np.sin(v)**2]
    slack=np.minimum(*(V@(ideal+components(hess(T,n))) for T in (TE,TH)))
    assert slack.min()>0
    # Every admissible lambda obeys normals @ lambda <= 1.
    normals=np.array([(-V@components(H)/slack).ravel() for H in MODES]).T
    if assay:
        mu,A=drive_fn(ANL)
        # At the lower temperature both solution branches have strictly
        # negative drive on the original polytope (verified below).
        normals=np.vstack((normals,-A[0]/mu(LOW)[0],A[0]/(-mu(HIGH)[0])))
    hull=ConvexHull(normals)
    eq=hull.equations
    assert max(eq[:,-1])<0
    vertices=-eq[:,:3]/eq[:,3,None]
    assert (normals[hull.vertices]@vertices.T).max()<1+1e-7
    return normals[hull.vertices],vertices

def local_bounds(X,planes,verts):
    """Outer bracket from polytope vertices and a fixed solid composition."""
    mu,A=drive_fn(X)
    def forces(T):
        v=mu(T)+verts@A.T
        return np.column_stack([v[:,0],np.logaddexp(v[:,1],v[:,0]-18895/(R*T)),
                                np.logaddexp(v[:,2],v[:,1]-24770/(R*T))])
    # A convex function on a polytope achieves its maximum at some vertex.
    hi=brentq(lambda t:forces(t).max(),TE,TH)
    # For each branch fix a feasible solid solution composition. Its driving
    # force is affine in lambda, bounding the optimized force from below.
    t=liquidus(X)[0]
    point=ZERO
    constraints=np.c_[planes,np.zeros(len(planes))]
    for _ in range(5):
        vals=mu(t)+A@point
        penalty=np.array([0.,18895.,24770.])
        w=np.exp(np.roll(vals,1)-penalty/(R*t)-f.solid(vals,t)[0:3])
        w[0]=0
        weights=np.diag(1-w)+np.diag(w)@np.roll(np.eye(3),1,axis=0)
        mix=np.sum(weights*np.log(np.where(weights>0,weights,1)),axis=1)
        lhs=np.vstack((constraints,np.c_[weights@A,-np.ones(3)]))
        def lower(T):
            rhs=np.r_[np.ones(len(planes)),mix+w*penalty/(R*T)-weights@mu(T)]
            res=linprog([0,0,0,1],A_ub=lhs,b_ub=rhs,bounds=(None,None))
            assert res.success
            return res
        t=brentq(lambda T:lower(T).fun,TE,hi,xtol=1e-7)
        point=lower(t).x[:3]
    return t,hi,point,verts[forces(hi).max(axis=1).argmax()]

def check_decreasing(X,verts,n=N):
    # -RT^2 * d(mu/RT)/dT equals the partial enthalpy relative to pure solids.
    # Bound it on temperature subintervals using each pure term's monotonicity.
    mu,A=drive_fn(X,n)
    shift=f.terms(X)[:,0]+DH*partial_shape(n)(*X[:2]).ravel()
    a=np.array([14518.,10847.,13763.])+shift
    b=np.array([21.494,23.978,20.962])
    c=np.array([.008709,.004950,.007211])
    d=2*np.array([265000.,107000.,0.])
    delta=(verts@A.T)
    diff=(delta[:,:-1]-delta[:,1:]).max(axis=0)
    penalty=np.array([18895.,24770.])
    for l,r in zip(np.linspace(TE,TH,17)[:-1],np.linspace(TE,TH,17)[1:]):
        lower=a+b*l-c*r**2-d/l
        assert min(lower)>0
        # A solute-to-host ratio below one bounds its fraction by one half.
        assert max(mu(l)[:-1]-mu(r)[1:]+diff-penalty/(R*r))<0
        assert min(lower[:-1]-penalty+lower[1:])>0
    assert np.max(verts@A.T+mu(TH))<-.1

@lru_cache(None)
def verified(lam):
    return certify(lam)

def witness(X,vertex):
    for scale in (.99,.98,.96,.90):
        lam=tuple(np.round(scale*vertex,3))
        try:
            verified(lam)
        except ValueError:
            continue
        T,solid=liquidus(X,lam)
        return (T,solid,*lam)
    raise RuntimeError("No certified interior example")

def run():
    check_family()
    rows=[]
    models=[]
    # Include every numbered Table 12 row with reported composition.
    for label,i,j,k,ref in f.ROWS[2:]:
        X=np.array([i,j,k])/100
        values=[liquidus(X,ZERO,n)[0] for n in [None,1,2,3,4]]
        assert abs(values[0]-f.liquidus(X)[0])<1e-7
        models.append([label,ref,*values])
    with (f.OUT/'heat_comparison.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['group','MSTDB_K','baseline_K','n1_K','n2_K','n3_K','n4_K'])
        w.writerows(models)
    m=np.array(models,float)
    err=m[:,2:]-m[:,1,None]
    print('RMS',np.sqrt(np.mean(err**2,axis=0)),'worst',np.max(abs(err),axis=0))
    outer1=outer_polytope(den=50,directions=32)
    outer2=outer_polytope(den=100,directions=64)
    for (label,i,j,k,ref),model in zip(f.ROWS[2:],models):
        X=np.array([i,j,k])/100
        check_decreasing(X,outer2[1])
        clo,chi,*_=local_bounds(X,*outer1)
        lo,hi,a,b=local_bounds(X,*outer2)
        low=witness(X,a)
        high=witness(X,b)
        assert clo-1e-5<=lo<=low[0]<=model[-1]<=high[0]<=hi<=chi+1e-5
        rows.append([label,i,j,k,ref,model[-1],lo,low[0],high[0],hi,clo,chi,*low[1:],*high[1:]])
        print(label,np.round(rows[-1][4:12],3),'spread',round(high[0]-low[0],3))
    with (f.OUT/'heat_bounds.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['group','LiF_pct','NaF_pct','KF_pct','MSTDB_K','n4_K','outer_lo_K',
                    'witness_lo_K','witness_hi_K','outer_hi_K','coarse_lo_K','coarse_hi_K',
                    'low_branch','low_Li','low_Na','low_K','high_branch','high_Li','high_Na','high_K'])
        w.writerows(rows)
    return rows

# ANL/CFCT-21/20 Tables 1, A.2 and ANL/CFCT-25/5 Table 2.
ANL=np.array([.479,.116,.405])
LOW,HIGH=749.05-2.1,749.05+2.1

def argonne():
    samples=[ANL,[.479,.117,.404],[.481,.114,.405],[.477,.116,.407]]
    for X in samples:
        print('ISS',X,liquidus(X,n=None),liquidus(X))
    original=outer_polytope(den=100,directions=64)
    check_decreasing(ANL,original[1])
    mu,A=drive_fn(ANL)
    drives=np.array([f.solid(mu(LOW)+A@v,LOW) for v in original[1]])
    assert np.max(drives[:,1:])<0
    planes,verts=outer_polytope(den=100,directions=64,assay=True)
    with (f.OUT/'heat_endpoint.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['group','outer_lo_K','outer_hi_K','low_example_K','high_example_K',
                    'Li_low','Na_low','K_low','Li_high','Na_high','K_high'])
        for label,i,j,k,ref in f.ROWS[2:]:
            X=np.array([i,j,k])/100
            lo,hi,a,b=local_bounds(X,planes,verts)
            low,high=witness(X,a),witness(X,b)
            for example in [low,high]:
                assert LOW<=liquidus(ANL,example[2:])[0]<=HIGH
            print('endpoint',label,np.round([lo,hi,low[0],high[0]],3))
            w.writerow([label,lo,hi,low[0],high[0],*low[2:],*high[2:]])

if __name__=='__main__':
    run()
    argonne()
