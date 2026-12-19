"""Draw the sensitivity comparison after running flinak_heat.py."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from flinak_heat import ANL, LOW,HIGH,liquidus

out=Path(__file__).resolve().parent
def read(filename):
    with (out/filename).open() as f:
        return {r['group']:r for r in csv.DictReader(f)}

before=read('heat_bounds.csv')
after=read('heat_endpoint.csv')
navy,teal,red,blue='#123650','#007465','#BD4C1F','#8AADC4'
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,3.6),gridspec_kw={'width_ratios':[1,1.18]})
for p in [ax,bx]:
    p.spines[['right','top','left']].set_visible(False)
    p.grid(axis='x',color='#E0E5EB',lw=.7)
    p.set_axisbelow(True)
    p.tick_params(colors=navy,labelsize=9)
    p.tick_params(axis='y',length=0)
ax.axvspan(LOW,HIGH,color=teal,alpha=.12)
ax.axvline(749.05,color=teal,ls='--',lw=1.3)
for i,X in enumerate([[.477,.116,.407],[.481,.114,.405],[.479,.117,.404],ANL]):
    for n,clr,name,offset in [(None,blue,'Reference',-.1),(4,red,'Heat matched',.1)]:
        ax.scatter(liquidus(X,n=n)[0],i+offset,s=37,color=clr,label=None if i else name)
ax.set(yticks=range(4),yticklabels=['Assay 3','Assay 2','Assay 1','Mean'],ylim=(-.55,4.18),
       xlim=(745,754),xlabel='Liquidus (K) at measured compositions')
ax.legend(loc='upper center',ncol=2,fontsize=8,frameon=False)
ax.set_title('A   Argonne endpoint, 749.05 ± 2.10 K',loc='left',color=navy,fontsize=11,pad=10)
for i,key in enumerate(['172','147','200','171','137','135','124']):
    for dataset,clr,name,offset in [(before,blue,'Before',.13),(after,teal,'After',-.13)]:
        r=dataset[key]
        bx.plot([float(r['outer_lo_K']),float(r['outer_hi_K'])],[i+offset]*2,lw=4,color=clr,label=None if i else name)
    bx.scatter(float(before[key]['MSTDB_K']),i,marker='D',s=21,color=red,zorder=3,label=None if i else 'MSTDB-TC')
bx.set(yticks=range(7),yticklabels=['172','147','200','171','137','135','124'],ylim=(-.55,7.4),
       xlabel='Liquidus (K) at each reported composition',ylabel='Group')
bx.set_title('B   Effect of imposing the endpoint interval',loc='left',color=navy,fontsize=11,pad=10)
bx.legend(loc='upper center',ncol=3,frameon=False,fontsize=8)
fig.tight_layout(w_pad=2)
for ext in ['png','pdf']:
    fig.savefig(out/('heat_sensitivity.'+ext),dpi=150)
