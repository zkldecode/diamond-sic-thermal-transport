"""Draw Fig. 3 from the archived search and the common-grid model comparison."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from matplotlib import font_manager
ROOT=Path(__file__).resolve().parent
model=pd.read_csv(ROOT/'model_curves_J_m2.csv')
trace=pd.read_csv(ROOT/'optimization_trace.csv')
family='Times New Roman' if 'Times New Roman' in {x.name for x in font_manager.fontManager.ttflist} else 'STIXGeneral'
plt.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.family':family,'font.size':11.5,'axes.labelsize':12.0,
                     'mathtext.fontset':'stix','axes.linewidth':0.9,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
                     'legend.frameon':False,'savefig.dpi':330})
fig,axes=plt.subplots(2,2,figsize=(8.2,6.76))
fig.subplots_adjust(left=.108,right=.975,bottom=.094,top=.965,wspace=.33,hspace=.66)
a,b,c,d=axes.flatten()
best=np.minimum.accumulate(trace.objective)
a.scatter(trace.evaluation,trace.objective,s=9,color='#728da0',alpha=.70,label='Candidate')
a.step(trace.evaluation,best,where='post',lw=1.7,color='#a13d2b',label='Running minimum')
a.set_yscale('log');a.set_ylabel('Objective');a.set_ylim(.03,5.5);a.legend(loc='upper right',fontsize=9.3)
b.step(trace.evaluation,best,where='post',color='#a13d2b',lw=1.7)
i=trace.objective.idxmin();x=trace.evaluation.iloc[i];y=trace.objective.iloc[i]
b.plot(x,y,marker='o',ms=4,color='#a13d2b')
b.annotate(f'{y:.5f} at {x}',xy=(x,y),xytext=(290,.073),ha='center',fontsize=10,arrowprops={'arrowstyle':'-','color':'#6b4d43','lw':.75})
b.set_ylabel('Running minimum');b.set_ylim(.041,.115);b.yaxis.set_major_locator(MaxNLocator(5))
for ax in (a,b):
    ax.set_xlim(0,505);ax.set_xlabel('Evaluation count');ax.set_xticks([0,100,200,300,400,500])
colors=['#222222','#276583','#b56825','#79648d']
names=['DFT','Morse_C6','Morse_only','Tersoff']
labels=['DFT','Morse + $C_6$','Morse only','Tersoff']
styles=['none','-','--','-.']
x=model.gap_A.to_numpy();sel=x>=1.1
data=[model[name].to_numpy() for name in names]
# Fig. 3 uses the 20-point evaluation grid for both predictions and reference.
xx=x[sel]
energy=[v[sel] for v in data]
force=[-10*np.gradient(v,xx) for v in energy]
def draw(ax,ys):
    for k,(y,co,ls,lb) in enumerate(zip(ys,colors,styles,labels)):
        ax.plot(xx,y,ls=ls,color=co,marker='o' if k==0 else None,ms=3.4,mfc='white',mew=.8,lw=1.45,label=lb,zorder=5-k)
for ax,ys in [(c,energy),(d,force)]:
    draw(ax,ys);ax.set_xlabel('Interplanar separation (Å)');ax.set_xlim(1.04,3.06);ax.set_xticks([1.1,1.5,2.0,2.5,3.0])
c.set_ylabel('Binding energy (J m$^{-2}$)');c.set_ylim(-8.2,2.5)
d.set_ylabel('Normal traction (GPa)');d.set_ylim(-133,390)
fig.legend(*c.get_legend_handles_labels(),loc='center',bbox_to_anchor=(.53,.502),ncol=4,fontsize=10.6,handlelength=2.3,columnspacing=1.5)
# Insets isolate the well and the attractive branch at the same sampled gaps.
ci=c.inset_axes([.54,.075,.41,.38]);draw(ci,energy);ci.set_xlim(1.39,1.55);ci.set_ylim(-3.26,-3.03);ci.set_xticks([1.42,1.50]);ci.set_yticks([-3.20,-3.10])
di=d.inset_axes([.46,.51,.49,.43]);draw(di,force);di.set_xlim(1.48,2.81);di.set_ylim(-116,8);di.set_xticks([1.6,2.2,2.8]);di.set_yticks([-100,-50,0])
for ix in [ci,di]:ix.tick_params(labelsize=8.1,length=2,pad=1.6)
for i,ax in enumerate(axes.flatten()):
    ax.text(-.18,1.035,f'({chr(97+i)})',transform=ax.transAxes,va='center',fontsize=14)
    ax.tick_params(length=4,pad=3)
fig.savefig(ROOT/'Figure_3.png',facecolor='white')
fig.savefig(ROOT/'Figure_3.pdf',facecolor='white')
plt.close(fig)
