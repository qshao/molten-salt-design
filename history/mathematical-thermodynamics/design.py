"""Plot only the composition design, with a hypothetical point for a rank test."""
import csv
from pathlib import Path
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', tempfile.mkdtemp(prefix='molthermo-mpl-'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import ConvexHull

folder = Path(__file__).resolve().parent
with (folder.parent/'project-a-electrolytes/data/processed/observations.csv').open() as f:
    xy = np.array([[float(r['molality_salt_1_mol_kg']),float(r['molality_salt_2_mol_kg'])]
                   for r in csv.DictReader(f) if r['split_id']=='ternary_primary_holdout'])
assert xy.shape==(28,2)
fig,ax=plt.subplots(figsize=(6.8,2.9),layout='constrained')
edge=xy[ConvexHull(xy).vertices]
ax.fill(*edge.T,color='#edf5f8',label='Composition hull')
for q in (.2,.5,.8):
    slope=.75*(1-q)/q
    end=min(3.36,2.4/slope)
    ax.plot([0,end],[0,slope*end],ls='--',color='#7293a1',lw=1)
    ax.text(end-.02,slope*end+.056,f'y = {q}',ha='right',color='#315363',fontsize=9)
ax.scatter(*xy.T,color='#15526c',s=21,zorder=4,label='28 reported compositions')
ax.scatter(.7,.975,marker='*',s=146,color='#c2441a',zorder=5,label='Proposed test point')
ax.annotate('y = 0.35',xy=(.7,.975),xytext=(.96,1.24),color='#a03817',fontsize=9,
            arrowprops={'arrowstyle':'-','color':'#a03817'})
ax.set(xlim=(0,3.5),ylim=(0,2.68),xlabel='MgCl₂ molality (mol/kg water)',ylabel='MgSO₄ molality (mol/kg water)')
ax.spines[['top','right']].set_visible(False)
ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=3,frameon=False,fontsize=8)
fig.savefig(folder/'design.pdf')
