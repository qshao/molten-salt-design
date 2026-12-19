"""Digitization sensitivity and tests of predictions with data withheld."""
import numpy as np
from itertools import product
from joint_test import Joint, phase_temp, phase, model_set, mixing, p, offset, background, write, HOT, COLD

def scale_test():
    # Vary the high-temperature data coherently, or move markers within
    # a small reading window. These are scenarios with no coverage level.
    rows=[]
    for h1,h2,c in product([-1,1],repeat=3):
        vals=[]
        for t,w in [(1176,h1*.03),(1360,h2*.05)]:
            k,h,u=mixing(t)
            vals.append(offset(k,h*(1+w)))
        hot=(vals[1]-vals[0])/184
        ratio=hot/(COLD+c*4.31)
        m=Joint('variance',hot=hot)
        rows.append([h1,h2,c,hot,ratio,m.fusion(),*p.scores(m)[1]])
    write('scale_test.csv','sign1176 sign1360 sign_cp hot_c ratio Hfus rms_DB max_DB',rows)
    rng=np.random.default_rng(130)
    vals=[]
    for _ in range(2000):
        co=[]
        for t in (1176,1360):
            k,h,u=mixing(t)
            co.append(offset(k+rng.uniform(-3,3,k.shape)/1680.5,h+rng.uniform(-3,3,h.shape)*6000/1236))
        vals.append((co[1]-co[0])/184)
    print('Reading perturbations, sampled min and max',min(vals),max(vals))
    print('Scale scenarios min and max',np.min(rows,axis=0),np.max(rows,axis=0))
    print('Lower bound for mean heat ratio',884*1083/(1176*1360))
    # Does a constant variance law calibrated to the cooler measurements
    # predict the warmer enthalpies? This complements the reverse split.
    for cold in [COLD-4.31,COLD,COLD+4.31]:
        m=Joint('variance',hot=cold*884*1083/(1176*1360))
        k,h,u=mixing(1360)
        e=background(k)+k*(1-k)*m.h(1360)[1]-h
        print('cold->hot',cold,p.metrics(e),sum(abs(e)<=u))
    for j in (1,2):
        li,t=phase(j)
        # Readout stress: move both coordinates by up to three pixels.
        for name in ['prior','variance','unequal']:
            m=model_set()[name]
            r=[]
            for l,y in zip(li,t):
                outcomes=[phase_temp(m,j,l+i*3/1160)-y+s*3/1.7 for i,s in product([-1,1],repeat=2)]
                r.append([max(0,min(outcomes),-max(outcomes)),max(abs(np.array(outcomes)))])
            print(j,name,'phase RMS, max under independent 3px reading shifts',
                  np.round([p.metrics(v) for v in np.array(r).T],2))
    for name in ['variance','unequal','finiteL','finiteH']:
        m=model_set()[name]
        for j in (1,2):
            grid=np.r_[np.linspace(.015,[.609823299,.510319538][j-1],81),
                       np.linspace([.609823299,.510319538][j-1],.985,81)[1:]]
            curve=np.array([phase_temp(m,j,l) for l in grid])
            assert np.all(np.diff(curve[:81])<0) and np.all(np.diff(curve[80:])>0)
        print(name, 'phase shape passed, free RMS and max',p.scores(m,False)[1])
if __name__=='__main__':
    scale_test()
