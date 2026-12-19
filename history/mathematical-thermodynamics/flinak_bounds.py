"""FLiNaK conditional stability study. Run with Python 3, NumPy, SciPy and SymPy."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq, root
import sympy as sp

# Sangster & Pelton (1987), Table A1, Eqs 21-25 and 31-33. J/mol, K.
R = 8.314462618
E = np.array([.465, .115, .42])
TE = 732.9
TEND = 1100.
NAMES = ['LiF', 'NaF', 'KF']
def fusion(T):
    return (np.array([14518.,10847.,13763.]) + T*np.array([128.435,156.584,127.035])
            + T**2*np.array([.008709,.004950,.007211])
            - T*np.log(T)*np.array([21.494,23.978,20.962])
            - np.array([265000.,107000.,0.])/T)

# Muggianu extrapolation. Binary x_j becomes (1 + x_j - x_i)/2 in pair coefficients.
x,y=sp.symbols('x y')
z=1-x-y
q=(x,y,z)
n=(1+y-x)/2
k=(1+z-x)/2
h=x*y*(-7565+368*n)+x*z*(-19251-1205*k+4732*k*k)-355*y*z
s=x*y*(-1.607-1.124*n)+x*z*(-1.375-3.146*(1-k))-2.541*y*z
p=x*y*z
d=[v-sp.Rational(str(e)) for v,e in zip(q,E)]
features=[h,s,p,p*d[0],p*d[1]]+[p*v*v for v in d]
jac=sp.Matrix(features).jacobian([x,y])
partials=sp.ones(3,1)*sp.Matrix(features).T + sp.Matrix([[1-x,-y],[-x,1-y],[-x,-y]])*jac.T
partial_fn=sp.lambdify((x,y),partials,'numpy',cse=True)
def terms(X):
    return partial_fn(*X[:2])
def coeff(T,lam=0.,anchor=None):
    return np.r_[1/(R*T),-1/R,np.zeros(3) if anchor is None else anchor,np.broadcast_to(lam,3)]

def chemical(X,T,lam=0.,anchor=None):
    with np.errstate(divide='ignore'):
        return np.log(X)+fusion(T)/(R*T)+terms(X)@coeff(T,lam,anchor)

def solid(mu,T):
    # Dilute substitution energies and ideal solid mixing, in pure solid references.
    li,na,kf=mu
    return np.array([li,np.logaddexp(na,li-18895/(R*T)),
                     np.logaddexp(kf,na-24770/(R*T))])

def anchor_coeff():
    na=np.log1p(-np.exp(-18895/(R*TE)))
    kf=np.log1p(-np.exp(na-24770/(R*TE)))
    return np.linalg.solve(terms(E)[:,2:5], [0.,na,kf]-chemical(E,TE))

B=anchor_coeff()

def eutectics():
    for i,j,appendix,target in [(0,1,False,922.15),(0,2,False,765.15),(1,2,False,992.15),(1,2,True,949.50)]:
        def equations(arg):
            f,T=arg
            X=np.zeros(3)
            X[i],X[j]=f,1-f
            mu=chemical(X,T)
            if appendix and i==1:
                mu[[i,j]] += (20-2*2.541*T)/(R*T)*X[[j,i]]**2
            return solid(mu,T)[[i,j]]
        ans=root(equations,[.5,900])
        assert ans.success and np.linalg.norm(ans.fun)<1e-8
        assert abs(ans.x[1]-target)<0.6
        print(NAMES[i],NAMES[j],ans.x, "alternate" if appendix else "main")
    def ternary(arg):
        a,b,T=arg
        return solid(chemical([a,b,1-a-b],T),T)
    ans=root(ternary,[*E[:2],TE])
    assert ans.success and np.linalg.norm(ans.fun)<1.e-8
    print("Unanchored ternary",ans.x)

def liquidus(X,lam=0.,anchor=B):
    assert min(X)>0 and abs(sum(X)-1)<1.e-10
    def drive(T):
        return solid(chemical(X,T,lam,anchor),T)
    # Positive driving force means at least one solid lowers the Gibbs energy.
    T=brentq(lambda T:max(drive(T)),TE-0.01,TEND)
    return T,NAMES[np.argmax(drive(T))]

def positive_patches(H):
    """Verify the total Hessian given its nonideal part H in RT units."""
    import math
    determinant=1+x*(1-x)*H[0,0]+y*(1-y)*H[1,1]-2*x*y*H[0,1]+p*H.det()
    F=sp.Poly(determinant,x,y)
    assert 3+3+H[0,0].subs({x:sp.Rational(1,3),y:sp.Rational(1,3)})>0
    # Duffy map x=u, y=(1-u)v maps the unit square onto the triangle.
    D=sp.Poly(F.as_expr().subs(y,(1-x)*y),x,y)
    m,n=D.degree(x),D.degree(y)
    choose=math.comb
    scale=math.lcm(*(int(v.q)*choose(m,i)*choose(n,j)
                     for (i,j),v in D.terms()))
    weights=[(i,j,int(v.p)*(scale//(int(v.q)*choose(m,i)*choose(n,j))))
             for (i,j),v in D.terms()]
    grid=[[sum(w*choose(a,i)*choose(b,j) for i,j,w in weights)
           for b in range(n+1)] for a in range(m+1)]
    def split(row):
        # de Casteljau at 1/2. All returned entries scaled by 2^degree.
        left,right=[],[]
        while row:
            left.append(row[0]<<(len(row)-1))
            right.append(row[-1]<<(len(row)-1))
            row=[a+b for a,b in zip(row,row[1:])]
        return left,right[::-1]
    def prove(net,depth=0):
        if min(map(min,net))>0:
            return 1
        if depth>=40:
            raise ValueError("No positivity certificate")
        halves=zip(*(split(row) for row in net))
        return sum(prove(list(zip(*half)),depth+1) for half in halves)
    return prove(grid)

def certify():
    """Rational Bernstein positivity on the simplex at both lambda and T endpoints."""
    def rat(f):
        return f.xreplace({v: sp.Rational(str(v)) for v in f.atoms(sp.Float)})
    for T in (TE,TEND):
        for lam in MODELS:
            # Certify the decimal representation of the anchoring coefficients.
            g=rat(h)/(sp.Rational(str(R))*sp.Rational(str(T)))-rat(s)/sp.Rational(str(R))
            g+=sum(rat(f)*sp.Rational(str(v)) for f,v in zip(features[2:],[*B,*np.broadcast_to(lam,3)]))
            H=sp.hessian(g,(x,y))
            print(T,lam,'exact positive Bernstein patches',positive_patches(H))
            if T==TE and np.isscalar(lam):
                for test,u,v in [(-43.62,342,288),(8.85,258,598)]:
                    if test*lam>0:
                        point={x:sp.Rational(u,1000),y:sp.Rational(v,1000)}
                        Htest=H+sp.Rational(str(round(test-lam,2)))*sp.hessian(rat(sum(features[-3:])),(x,y))
                        Htest+=sp.hessian(sum(qi*sp.log(qi) for qi in q),(x,y))
                        assert Htest.subs(point).det()<0
                        print(test,'excluded at',u/1000,v/1000)

# Table 12 of doi:10.1021/acs.jced.5c00421. Model outputs only.
ROWS=[
    ('nominal',46.5,11.5,42.0,733.5),('preliminary',45.0,13.7,41.3,762.0),
    ('124',46.4,11.4,42.2,735.2),('135',47.9,11.5,40.6,751.7),
    ('137',46.1,11.6,42.3,737.8),('147',44.1,12.9,43.0,754.4),
    ('171',44.3,11.9,43.8,759.8),('172',46.6,11.8,41.6,735.6),
    ('200',45.4,11.4,43.2,749.1)]
LAM=(-43.60,0.,8.84)
MODELS=[LAM[0],LAM[2],(-85,0,0),(30,0,0),(0,-65,0),(0,13,0),(0,0,-65),(0,0,29)]
OUT=Path(__file__).resolve().parent

def comparison():
    table=[]
    for label,a,b,c,ref in ROWS:
        X=np.array([a,b,c])/100
        vals=[liquidus(X,lam) for lam in LAM]
        temps,phases=zip(*vals)
        if label=='nominal':
            assert np.max(np.abs(np.asarray(temps)-TE))<1e-8
        else:
            assert len(set(phases))==1 and temps[0]<temps[1]<temps[2]
        table.append([label,a,b,c,ref,*temps,phases[0] if label!='nominal' else 'all'])
    with (OUT/'flinak_comparison.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['row','LiF_mol_pct','NaF_mol_pct','KF_mol_pct','MSTDB_TC_K',
                         'lambda_minus_43_60_K','lambda_0_K','lambda_8_84_K','primary_family'])
        writer.writerows(table)
    delta=np.array([np.array(line[5:8])-line[4] for line in table])
    for title,err in [('all',delta),('numbered',delta[2:])]:
        print(title,'RMS',np.sqrt((err**2).mean(axis=0)),'max abs',abs(err).max(axis=0))
    print('span',np.ptp(delta,axis=1))
    with (OUT/'flinak_directional.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['row','lambda_Li','lambda_Na','lambda_K','liquidus_K','primary_family'])
        for name,a,b,c,ref in ROWS:
            X=np.array([a,b,c])/100
            for model in MODELS:
                temp,phase=liquidus(X,model)
                writer.writerow([name,*np.broadcast_to(model,3),temp,phase if name!='nominal' else 'all'])
    return table

def plot(table):
    import matplotlib.pyplot as plt
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(10.8,4.4),gridspec_kw={'width_ratios':[1,1.12]})
    navy,blue,orange='#123650','#08756F','#BE521F'
    for panel in [ax,ax2]:
        panel.spines[['right','top']].set_visible(False)
        panel.tick_params(colors=navy,labelsize=9)
        panel.set_axisbelow(True)
    v=np.linspace(-2,2,161)
    for lam,color,style in zip(LAM,[blue,navy,orange],['--','-',':']):
        vals=[liquidus(E+np.array([u,0,-u])/100,lam)[0] for u in v]
        assert min(-np.diff(vals[:81]))>0 and min(np.diff(vals[80:]))>0
        ax.plot(v,vals,style,color=color,lw=2.1,label=f'λ = {lam:g}')
    ax.grid(axis='y',alpha=.22)
    ax.set(xlabel='LiF change in mol percentage points\nKF balances the change, NaF fixed at 11.5 mol%',ylabel='Liquidus temperature (K)',xticks=[-2,-1,0,1,2])
    ax.set_title('A    Moving away from the eutectic',loc='left',color=navy,fontsize=12,pad=12)
    ax.legend(frameon=False,fontsize=9,loc='upper center')
    ax.text(-1.95,733,'KF-rich solid',color=blue,fontsize=9)
    ax.text(.60,733,'LiF solid',color=blue,fontsize=9)
    rows=sorted(table[2:],key=lambda r:r[4])
    for j,(_,a,b,c,ref,lo,mid,hi,_) in enumerate(rows):
        ax2.plot([lo,hi],[j,j],lw=5,color=blue,solid_capstyle='round',label='Stable examples' if not j else None)
        ax2.plot(mid,j,'o',mec=navy,mfc='white',ms=6,label='λ = 0' if not j else None)
        ax2.plot(ref,j,'D',color=orange,ms=5,label='MSTDB-TC' if not j else None)
    ax2.set(yticks=range(len(rows)),yticklabels=[r[0] for r in rows],xlabel='Liquidus temperature (K)\nCalculated values at reported compositions',ylabel='Round-robin group')
    ax2.set_ylim(-.55,len(rows)+.55)
    ax2.grid(axis='x',alpha=.22)
    ax2.legend(frameon=False,loc='upper left',ncol=3,fontsize=8,columnspacing=1.2)
    ax2.set_title('B    Model comparison at fixed composition',loc='left',color=navy,fontsize=12,pad=12)
    fig.tight_layout(pad=1.0,w_pad=2.2)
    fig.savefig(OUT/'flinak_sensitivity.pdf')
    fig.savefig(OUT/'flinak_sensitivity.png',dpi=150)
    plt.close(fig)

def fusion_check():
    # Integral enthalpy of liquid relative to the three coexisting solids at TE.
    u=np.exp(-18895/(R*TE))
    v=(1-u)*np.exp(-24770/(R*TE))
    kf=E[2]/(1-v)
    na=(E[1]-kf*v)/(1-u)
    assert min(kf,na,1-kf-na)>0
    def relative_enthalpy(T):
        dt=0.001
        return fusion(T)-T*(fusion(T+dt)-fusion(T-dt))/(2*dt)
    heat=E@(relative_enthalpy(TE)+terms(E)[:,0])-kf*v*24770-na*u*18895
    print('Heat of fusion, J/mol',heat)
    assert abs(heat-20753.38)<.01
    # Counterexample to the simplest enthalpy match at unchanged eutectic.
    C=(18051.-heat)/np.prod(E)
    co=coeff(TEND,0,B)
    co[2]+=C/R*(1/TEND-1/TE)
    g=sum(r*c for r,c in zip(features,co))+sum(qi*sp.log(qi) for qi in q)
    H=sp.hessian(g,(x,y)).subs({x:.39,y:.41})
    eig=np.linalg.eigvalsh(np.array(H,float))
    print('Rejected heat correction',C,'J/mol, curvature eigenvalues',eig)
    assert eig[0]<0

if __name__=='__main__':
    assert max(abs(fusion(T)[i]) for i,T in enumerate([1121.3,1269.,1130.]))<1.2
    eutectics()
    print('anchor',B)
    for lam in LAM:
        assert np.max(abs(solid(chemical(E,TE,lam,B),TE)))<1e-12
    certify()
    fusion_check()
    plot(comparison())
