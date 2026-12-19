"""Compare equimolar excess Gibbs energies without fitting any additional input."""
import csv
import numpy as np
from coordination import OUT, R, TB, SREF, Joint, Cooperative, write

def run():
    rows=[]
    with (OUT/'coordination_scores.csv').open() as src:
        for row in csv.DictReader(src):
            if row['case']=='inverse_square':
                o=Joint('variance',hot=4*float(row['hot_CpE']))
            else:
                o=Cooperative.__new__(Cooperative)
                o.m,o.field,o.J=[float(row[k]) for k in ['m','h_K','J_K']]
                o.na=8.34
            for t in [TB,818.15,900.,1000.,1100.,1176.,1250.,1360.]:
                g=-18670.5/4-SREF*t+R*t*o.q(t)[1]/4
                if t==TB:
                    assert abs(g-(-18670.5/4-SREF*t))<1e-7
                rows.append([row['case'],t,g,g/(R*t),np.exp(g/(R*t))])
    write('coordination_probe.csv','case T Gex ln_gamma_geometric gamma_geometric',rows)

if __name__=='__main__':
    run()
