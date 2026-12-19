"""A uniform bound with an unknown constant background and an observed hot mean.

Clear denominators and map the population ratio q in [0,Qmax] to z=q/(Qmax-q).
All polynomial coefficients for each individual secant then decrease in d.
Interval arithmetic encloses each coefficient for the continuum of gaps.
"""
from functools import lru_cache
from fractions import Fraction as Q
from mpmath import iv
from vapors import save
from joint_grid import CENTER,SCALE
iv.dps=30

INTERVALS=((800,850),(1000,1050),(1250,1300),(1176,1360))
s=[Q(1,a*b) for a,b in INTERVALS]
W=(s[1]-s[2])/(s[0]-s[2])
B=Q(83,1000)
Qmax=1
def exact(q):
    return iv.mpf(q.numerator)/q.denominator

@lru_cache(None)
def evaluate(d):
    t=exact(d)
    exp=[(iv.exp(-2*t/a),iv.exp(-2*t/b)) for a,b in INTERVALS]
    out=[]
    for i,(a,b) in enumerate(INTERVALS):
        f=(exp[i][1]-exp[i][0])/(2*t*(b-a)) if d else exact(s[i])
        poly=[f]
        for j,r in enumerate(exp):
            if i==j:continue
            for value in r:
                poly=[x+y*(1+Qmax*value) for x,y in zip([*poly,0],[0,*poly])]
        out.append(poly)
    return out

def certify(l,u,report):
    low,high=evaluate(u),evaluate(l)
    w=exact(W)
    gaps=[w*low[0][i]+(1-w)*low[2][i]+exact(B)*low[3][i]-high[1][i] for i in range(7)]
    if all(g>0 for g in gaps):
        report.append([float(l),float(u),min(float(g.a) for g in gaps)])
        return
    assert u-l>Q(1,50000)
    mid=(l+u)/2
    certify(l,mid,report)
    certify(mid,u,report)

def run(max_ratio=1,bound=83):
    global B,Qmax
    evaluate.cache_clear()
    Qmax=max_ratio
    B=Q(bound,1000)
    # For d>=5000 the middle term alone is smaller than (1-W)*C3.
    tail=iv.mpf(1250*1300)/(1000*1050)*iv.exp(-10000*(iv.mpf(1)/1050-iv.mpf(1)/1250))*(1+Qmax*iv.exp(-iv.mpf(10000)/1300))**2
    assert tail<1-exact(W)
    report=[]
    certify(Q(0),Q(5000),report)
    assert sum(r[1]-r[0] for r in report)==5000
    save(f'binary_proof_{max_ratio}.csv','gap_start_K gap_end_K lower_margin',report)
    upper=(CENTER[1]-CENTER[0]+sum(SCALE))/184
    print('weight, tail, intervals, upper on D0',float(W),tail,len(report),float(B)*upper)
if __name__=='__main__':
    run()
    run(32,286)
    run(70,385)
