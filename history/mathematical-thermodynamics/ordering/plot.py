"""Show experimental data and model comparisons."""
import matplotlib.pyplot as plt
from joint_test import *
models=model_set()
navy,teal,red,grey,amber='#192E48','#007968','#BD4B24','#586D88','#B48328'
fig,axes=plt.subplots(1,2,figsize=(10.45,4.05))
for ax in axes:
    ax.grid(axis='y',color='#DAE2EA',lw=.6)
    ax.set_axisbelow(True)
    ax.tick_params(colors=navy,labelsize=9)
    ax.spines[['top','right']].set_visible(False)
a,b=axes
for t,col,marker in [(1176,navy,'v'),(1360,red,'^')]:
    k,h,u=mixing(t)
    a.errorbar(k,h/1000,yerr=u/1000,fmt=marker,color=col,ms=4,capsize=2,label=f'{t} K')
    l=np.linspace(.02,.98,141)
    a.plot(l,(background(l)+l*(1-l)*models['variance'].h(t)[1])/1000,color=col,lw=1.6)
    if t==1360:
        a.plot(l,(background(l)+l*(1-l)*models['previous'].h(t)[1])/1000,color=grey,ls='--',label='Previous, 1360 K')
a.set(xlabel='KF mole fraction',ylabel='Mixing enthalpy (kJ/mol)',ylim=(-5.7,.25))
a.set_title('A   Direct mixing data constrain the slope',loc='left',color=navy,fontsize=11)
a.legend(ncol=3,fontsize=8,loc='lower center',frameon=False,columnspacing=1.1)
ts=np.linspace(795,1400,201)
for key,lbl,col,ls in [('variance','Variance',teal,'-'),('unequal','Unequal weights',red,'--'),('finiteL','Equal weights, low gap',navy,':')]:
    m=models[key]
    b.plot(ts,[m.cp(t)[1]/4 for t in ts],color=col,label=lbl,ls=ls,lw=2)
for l,r,c in [(884,1083,COLD),(1176,1360,HOT)]:
    b.hlines(c/4,l,r,lw=4,color=amber,label='Interval means' if l==884 else None)
b.fill_between([884,1083],(COLD-4.31)/4,(COLD+4.31)/4,color=amber,alpha=.14)
b.set(xlabel='Temperature (K)',ylabel='Equimolar excess heat capacity (J/mol/K)',ylim=(0,15))
b.legend(loc='upper right',frameon=False,fontsize=8)
b.set_title('B   Similar fits diverge below 900 K',loc='left',color=navy,fontsize=11)
fig.tight_layout(pad=1.0,w_pad=1.8)
for ext in ['pdf','png']:
    fig.savefig(OUT/('ordering.'+ext),dpi=145)
