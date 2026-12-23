"""Reproduce the three-seed PPR curves in Fig. 8 and their numerical table."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

family = 'Times New Roman' if 'Times New Roman' in {f.name for f in font_manager.fontManager.ttflist} else 'STIXGeneral'

ROOT = Path(__file__).resolve().parent
plt.rcParams.update({'font.family':family, 'font.size':17,'axes.labelsize':20,'axes.titlesize':21,'axes.linewidth':1.2,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'pdf.fonttype':42,'svg.fonttype':'path'})
colors=['#3B68A8','#389B9B','#76A653','#D7973B','#C45463']
fig,axs=plt.subplots(1,2,figsize=(12.8,5.1))
fig.subplots_adjust(left=.08,right=.985,bottom=.19,top=.84,wspace=.25)
rows=[]
for T,color in zip([250,300,350,400,450],colors):
    data=[pd.read_csv(ROOT/'inputs'/f'seed{s}'/f'{T}K_spectra.csv') for s in [1,2,3]]
    f=data[0].frequency_THz.to_numpy()
    assert all(np.allclose(f,d.frequency_THz) for d in data)
    for ax,side in zip(axs,['SiC','Diamond']):
        v=np.array([d[f'{side}_total_spectral_PR'] for d in data])
        p=np.array([d[f'{side}_total_PDOS_per_THz'] for d in data])
        valid=np.isfinite(v)&(p>=p.max(axis=1)[:,None]*1e-4)
        good=valid.all(axis=0)
        mean=np.where(good,v.mean(axis=0),np.nan)
        sd=np.where(good,v.std(axis=0,ddof=1),np.nan)
        assert np.all((v[valid]>=0)&(v[valid]<=1+1e-8))
        ax.plot(f,mean,color=color,lw=1.55,label=f'{T} K')
        rows.extend(zip([T]*len(f),[side]*len(f),f,*v,valid.sum(axis=0),mean,sd))
for ax,side,label in zip(axs,['SiC','Diamond'],['(a)','(b)']):
    ax.set(xlim=(0,50),ylim=(0,1.23),xlabel='Frequency (THz)',ylabel='Spectral participation ratio')
    ax.set_yticks(np.arange(0,1.01,.2))
    ax.set_title(side,pad=15)
    ax.text(-.14,1.10,label,transform=ax.transAxes,fontsize=23)
    ax.legend(loc='upper center',ncol=3,frameon=False,fontsize=13,handlelength=1.5,columnspacing=.9)
for ax,box,limits,xticks,yticks in [
    (axs[0],[.49,.52,.46,.28],(18,25,.10,.38),[18,20,22,24],[.1,.2,.3]),
    (axs[1],[.36,.15,.40,.31],(0,10,.30,1.02),[0,5,10],[.4,.6,.8,1.0])
]:
    ins=ax.inset_axes(box)
    for line in ax.lines:
        ins.plot(line.get_xdata(),line.get_ydata(),color=line.get_color(),lw=1.35)
    x0,x1,y0,y1=limits
    ins.set(xlim=(x0,x1),ylim=(y0,y1),xticks=xticks,yticks=yticks)
    ins.tick_params(labelsize=12,length=3,pad=3)
    ins.set_title(f'{x0}–{x1} THz',fontsize=13,pad=5)
    for spine in ins.spines.values(): spine.set_linewidth(.9)
    ax.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,fill=False,edgecolor='#777777',linewidth=.9,linestyle=(0,(3,3))))
for ext in ['pdf']:
    fig.savefig(ROOT/f'FreeZ_PPR_three_seed_mean.{ext}',dpi=450,facecolor='white')
plt.close(fig)
pd.DataFrame(rows,columns=['T_K','material','frequency_THz','seed1_PPR','seed2_PPR','seed3_PPR','valid_seed_count','mean_3seeds','SD_3seeds']).to_csv(ROOT/'FreeZ_PPR_mean_data.csv',index=False)
