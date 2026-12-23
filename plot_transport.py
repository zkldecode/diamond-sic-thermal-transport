"""Reproduce Figs. 5, 6, 7, 9 and 10 from the deposited tables and spectra."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parent
T = np.array([250,300,350,400,450])
family = 'Times New Roman' if 'Times New Roman' in {f.name for f in font_manager.fontManager.ttflist} else 'STIXGeneral'
plt.rcParams.update({'font.family':family,'font.size':11,'axes.labelsize':12,'mathtext.fontset':'stix',
                     'axes.linewidth':.85,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,
                     'ytick.right':True,'legend.frameon':False,'legend.fontsize':9.5,'pdf.fonttype':42,
                     'axes.unicode_minus':True,'pdf.compression':8,'path.simplify':False})
def read(name):
    return pd.read_csv(ROOT/name)

def tag(a, i, x=-.135, y=1.045):
    a.text(x, y, '('+chr(97+i)+')', va='bottom',ha='left',fontsize=13,transform=a.transAxes)

def save(fig,n,folder):
    fig.savefig(folder/('Figure_%02d.pdf'%n),dpi=650,facecolor='white')
    plt.close(fig)

def size_scan(folder):
    summary=read('size/Si_size_summary.csv').set_index('case')
    blocks=read('size/Si_size_block_statistics.csv')
    exchange=read('size/Si_heat_exchange.csv')
    temp=read('size/Si_temperature_profiles.csv')
    keys=[['A1x1_L%dnm'%L for L in (10,20,30,40)],['Ahalf_L20nm','A1x1_L20nm','A1x2_L20nm','A2x1_L20nm','A2x2_L20nm']]
    labels=[['10 nm','20 nm','30 nm','40 nm'],[r'$A_0/2$','1 × 1','1 × 2','2 × 1','2 × 2']]
    colors=['#276cac','#c9403b','#188575','#8852aa','#cb821e']
    fig,axes=plt.subplots(2,3,figsize=(11.7,5.98),gridspec_kw={'width_ratios':[1,1.18,1]})
    fig.subplots_adjust(left=.063,right=.982,bottom=.111,top=.938,wspace=.346,hspace=.428)
    for i,ax in enumerate(axes.flat):
        tag(ax,i,-.14,1.021)
        ax.tick_params(labelsize=10)
    for row,(a,b,c) in enumerate(axes):
        handles=[]
        for j,k in enumerate(keys[row]):
            vals=blocks[blocks.case==k].R_m2K_GW.to_numpy()
            assert len(vals)==5
            np.testing.assert_allclose([vals.mean(),vals.std(ddof=1)],summary.loc[k,['R_mean_m2K_GW','R_SD_m2K_GW']].to_numpy(dtype=float))
            co=colors[j]
            mk='os^Dv'[j]
            pos=(j+1)*10 if row==0 else j
            a.errorbar(pos,vals.mean(),yerr=vals.std(ddof=1),color=co,fmt=mk,ms=5,mfc='white',mew=1,lw=1.1,capsize=3)
            q=temp[(temp.case==k)&(temp.block==1)&(temp.T_mean_K>100)]
            for side in (q.z_minus_interface_nm<0,q.z_minus_interface_nm>=0):
                z=q[side].z_minus_interface_nm.to_numpy()
                mean=q[side].T_mean_K.to_numpy()
                sd=q[side].T_SD_K.to_numpy()
                b.fill_between(z,mean-sd,mean+sd,color=co,alpha=.13,lw=0)
                b.plot(z,mean,lw=.87,ms=2.35,marker=mk,mew=.55,mfc='white',c=co)
            q=exchange[exchange.case==k]
            for field,ls in [('Q_hot_into_system_J_m2','-'),('Q_cold_into_system_J_m2','--')]:
                c.plot(q.time_ps,q[field],c=co,ls=ls,lw=.9,marker=mk,ms=2.6,mew=.5,markevery=2,mfc='white' if ls=='--' else co)
            handles.append(Line2D([],[],color=co,lw=1,marker=mk,ms=4.1,mfc='white',label=labels[row][j]))
        a.set(ylim=(.70,1.125),yticks=np.arange(.7,1.11,.1),ylabel=r'ITR (m$^2$ K GW$^{-1}$)')
        if row==0:
            a.set(xlim=(6,44),xticks=[10,20,30,40],xlabel=r'Length, $L$ (nm)')
        else:
            a.set(xlim=(-.5,4.5),xticks=range(5),xlabel='Cross section')
            a.set_xticklabels(labels[1],fontsize=9.2)
        kw=dict(handles=handles,ncol=2,frameon=False,columnspacing=1.05,handlelength=1.38,handletextpad=.44,labelspacing=.21,fontsize=9)
        a.grid(axis='y',color='#ebedef',lw=.5)
        a.set_axisbelow(True)
        if not row: a.legend(loc='upper center',**kw)
        b.set(xlim=((-21,21) if row==0 else (-10.4,10.4)),xticks=([-20,-10,0,10,20] if row==0 else [-10,-5,0,5,10]),
              ylim=(241,359),yticks=[260,280,300,320,340],ylabel='Temperature (K)',xlabel='Distance from interface (nm)')
        b.axvline(0,color='#777777',ls=':',lw=.75)
        b.text(.065,.072,'SiC',transform=b.transAxes,fontsize=10)
        b.text(.69,.223,'Diamond',transform=b.transAxes,fontsize=10)
        b.legend(loc='lower left',bbox_to_anchor=(.0,.23),**kw)
        c.set(xlim=(0,250),xticks=np.arange(0,251,50),ylim=(-22,22),yticks=[-20,-10,0,10,20],
              xlabel='Production time (ps)',ylabel=r'Heat exchanged / area (J m$^{-2}$)')
        c.axhline(0,color='#bbbbbb',lw=.65,zorder=0)
        kw.update(frameon=True)
        c.legend(loc='center',bbox_to_anchor=(.69,.50),title='Hot (+) / cold (−)',title_fontsize=9,facecolor='white',
                 edgecolor='none',framealpha=1,borderpad=.25,**kw)
    save(fig,5,folder)

def free_end(folder):
    R=read('transport/released_end_resistance.csv')
    gap=read('relaxation/NEMD/Fig6_gap_traction_three_seeds.csv')
    temp=read('transport/Fig6b_temperature_mean_SD.csv')
    raw=read('transport/Fig6b_aligned_temperature_by_seed.csv')
    check=raw.groupby(['T_K','z_relative_nm']).temperature_K.agg(['mean','std']).reset_index()
    np.testing.assert_allclose(temp.values,check.values,atol=1e-7)
    fig,axes=plt.subplots(2,2,figsize=(9.6,7.50))
    fig.subplots_adjust(left=.105,right=.976,bottom=.094,top=.95,wspace=.315,hspace=.39)
    a,b,c,d=axes.flat
    a.plot(T,R.R_m2K_GW,ls='--',color='#777',lw=1)
    for t,col,m in zip(T,['#486D94','#9279AA','#C99A55','#4D9B8C','#C3667D'],'ovs^D'):
        row=R[R.T_K==t].iloc[0]
        a.errorbar(t,row.R_m2K_GW,yerr=row.R_seed_SD,fmt=m,color=col,ms=5,capsize=3,lw=1.2)
        q=temp[temp.T_K==t]
        x=q.z_relative_nm.to_numpy()
        y=q['mean'].to_numpy()
        sd=q['std'].to_numpy()
        b.plot(x,y,marker=m,ms=3.1,mfc='white',mew=.75,lw=.95,color=col,label=f'{t} K')
        b.fill_between(x,y-sd,y+sd,color=col,alpha=.15,lw=0)
    a.set(xlabel=r'Nominal temperature, $T_0$ (K)',ylabel=r'ITR (m$^2$ K GW$^{-1}$)',ylim=(.78,.99),xticks=T)
    a.text(.048,.062,r'Mean ± SD ($n=3$)',transform=a.transAxes,fontsize=10.5)
    b.axvline(0,color='#777777',ls=':',lw=1)
    b.set(xlim=(-10,10),ylim=(185,540),xlabel='Distance from interface (nm)',ylabel='Temperature (K)',xticks=[-10,-5,0,5,10])
    for x,name in ((.22,'SiC'),(.74,'Diamond')):
        b.text(x,.96,name,transform=b.transAxes,ha='center',va='top')
    b.legend(ncol=2,loc='upper right',bbox_to_anchor=(.995,.88),labelspacing=.22,handlelength=1.7,columnspacing=.7)
    for stage,col,m in [('NPT','#4D87AE','o'),('NEMD','#C7677E','s')]:
        q=gap[gap.stage==stage].sort_values('T0_K')
        for ax,mean,sd in [(c,'gap_mean_A','gap_sample_SD_A'),(d,'traction_on_diamond_mean_GPa','traction_on_diamond_sample_SD_GPa')]:
            ax.errorbar(q.T0_K,q[mean],yerr=q[sd],fmt=m+'--',c=col,mfc='white',ms=4.7,capsize=3,lw=1.1,label=f'{stage} (last 125 ps)')
    c.set(ylabel=r'Interplanar separation, $d$ (Å)',xlabel=r'Nominal temperature, $T_0$ (K)',xticks=T)
    d.set(ylabel=r'Normal traction, $\sigma_n$ (GPa)',xlabel=r'Nominal temperature, $T_0$ (K)',xticks=T)
    d.axhline(0,color='#888888',lw=.8)
    for ax in [c,d]:ax.legend(loc='lower right',fontsize=9.3)
    for j,ax in enumerate(axes.flat):tag(ax,j,-.185,.999)
    save(fig,6,folder)

def overlap(folder):
    fig,axes=plt.subplots(2,2,figsize=(9.9,6.98))
    fig.subplots_adjust(left=.086,right=.98,bottom=.129,top=.949,wspace=.264,hspace=.427)
    a,b,c,d=axes.flat
    colors=['#285993','#148a90','#76994e','#d38c2b','#c44340']
    bands=[0,5,10,15,20,25,30,40,50,200]
    rows=[]
    for it,t in enumerate(T):
        tables=[read(f'spectra/inputs/seed{s}/{t}K_spectra.csv') for s in [1,2,3]]
        f=tables[0].frequency_THz.to_numpy()
        for q in tables:
            np.testing.assert_allclose(q.frequency_THz,f)
        for ax,side in zip((a,b),['SiC','Diamond']):
            vals=np.mean([q[side+'_total_PDOS_per_THz'] for q in tables],axis=0)
            ax.plot(f[f<=50],vals[f<=50],lw=1.12,color=colors[it],label=f'{t} K')
        rows.append([[trapezoid(q[k+'_overlap_per_THz'],f) for k in ('total','in_plane','out_of_plane')] for q in tables])
        v=np.array([[trapezoid(q.total_overlap_per_THz[(f>=lo)&(f<=hi)],f[(f>=lo)&(f<=hi)]) for lo,hi in zip(bands[:-1],bands[1:])] for q in tables])
        np.testing.assert_allclose(v.sum(axis=1),np.array(rows[-1])[:,0])
        d.bar(np.arange(len(bands)-1)+(it-2)*.154,v.mean(axis=0),.154,yerr=v.std(axis=0,ddof=1),
              color=colors[it],error_kw=dict(ecolor='#25292b',lw=.65,capsize=1.0,capthick=.65),label=f'{t} K')
    for ax,side in zip((a,b),['SiC','Diamond']):
        ax.set(xlim=(0,50),xlabel='Frequency (THz)',ylabel=r'Normalized PDOS (THz$^{-1}$)')
        ax.text(.026,.948,side,transform=ax.transAxes,va='top')
        ax.legend(loc='upper right',handlelength=1.8,labelspacing=.27,borderpad=.1)
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    v=np.array(rows)
    for i,(label,col,mk) in enumerate(zip(['Total','In-plane','Out-of-plane'],['#264976','#cf8030','#208c87'],'os^')):
        c.errorbar(T,v[:,:,i].mean(axis=1),yerr=v[:,:,i].std(axis=1,ddof=1),color=col,marker=mk,ms=4,lw=1.1,capsize=3,label=label)
    c.set(xlabel=r'Nominal temperature, $T_0$ (K)',xticks=T,xlim=(240,460),ylim=(.422,.518),ylabel=r'Spectral overlap, $S$')
    c.legend(loc='upper left',borderpad=.1,labelspacing=.25)
    d.set(xticks=np.arange(len(bands)-1),ylabel='Integrated spectral overlap',xlabel='Frequency band (THz)',ylim=(0,.155))
    d.set_xticklabels([f'{lo}–{hi}' for lo,hi in zip(bands[:-1],bands[1:])],rotation=43,ha='right',rotation_mode='anchor',fontsize=10)
    d.margins(x=.025)
    d.legend(loc='upper left',labelspacing=.23,borderpad=.1,handlelength=1.65)
    for j,ax in enumerate(axes.flat):tag(ax,j,-.15,1.007)
    print('Overlap by temperature (total, in-plane, out-of-plane):',v.mean(axis=1))
    save(fig,7,folder)

def spectral(folder):
    df=read('transport/shc_summary.csv')
    df=df[df.boundary_mode=='free'].sort_values('temperature_K')
    q=read('transport/shc_all_band_contributions.csv')
    fig,(a,b)=plt.subplots(1,2,figsize=(9.7,3.59))
    fig.subplots_adjust(left=.083,right=.985,top=.91,bottom=.19,wspace=.276)
    colors=['#2675ac','#168d80','#d69317','#bf4655']
    lohi=[(0,15),(15,20),(20,25),(25,30),(30,45)]
    for i,(_,row) in enumerate(df.iterrows()):
        qq=q[q.case==row.case_name].sort_values('low_THz')
        np.testing.assert_allclose(qq.G_GW_m2_K.sum(),row.G_spectral_GW_m2_K,atol=1e-6)
        np.testing.assert_allclose(qq[['low_THz','high_THz']].values[:5],lohi)
        a.bar(np.arange(5)+(i-1.5)*.188,qq.G_GW_m2_K.to_numpy()[:5],.188,color=colors[i],label=f'{row.temperature_K} K')
    a.set(xticks=np.arange(5),xticklabels=[f'{l}–{h}' for l,h in lohi],ylim=(0,.82),xlabel='Frequency band (THz)',ylabel=r'$G_{\mathrm{band}}$ (GW m$^{-2}$ K$^{-1}$)')
    a.legend(ncol=2,handlelength=1.4,columnspacing=.9)
    for name,key,style,mk,co in [('Spectral integral','G_spectral_GW_m2_K','-','o','#444444'),('Heat baths','G_bath_GW_m2_K','--','s','#888888')]:
        b.plot(df.temperature_K,df[key],ls=style,color=co,lw=1.15)
        b.scatter(df.temperature_K,df[key],s=29,marker=mk,facecolors=colors if mk=='o' else 'white',edgecolors=colors,linewidths=1.15,zorder=3)
    b.legend(handles=[Line2D([],[],color='#444444',lw=1.15,marker='o',ms=4.5,label='Spectral integral'),
                      Line2D([],[],color='#888888',lw=1.15,ls='--',marker='s',ms=4.5,mfc='white',label='Heat baths')],loc='lower right')
    b.set(xticks=T,xlim=(235,465),ylim=(.96,1.26),xlabel=r'Nominal temperature, $T_0$ (K)',ylabel=r'$G$ (GW m$^{-2}$ K$^{-1}$)')
    b.text(.035,.95,r'Free $z$',transform=b.transAxes,va='top')
    for j,ax in enumerate((a,b)):tag(ax,j,-.153,1.008)
    save(fig,9,folder)

def pressure(folder):
    df=read('transport/plot_data.csv')
    ref=df[df.dataset=='free_z'].sort_values('T_K')
    fixed=df[df.dataset!='free_z'].sort_values(['initial_gap_label_A','T_K'])
    gaps=fixed.initial_gap_label_A.unique()
    rel=fixed.relative_to_freez_percent.to_numpy().reshape(len(gaps),len(T))
    np.testing.assert_allclose(rel,100*(fixed.R_m2K_GW.to_numpy().reshape(len(gaps),len(T))/ref.R_m2K_GW.to_numpy()-1))
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.5,3.74),gridspec_kw={'width_ratios':[1,1.05,1.12]})
    fig.subplots_adjust(left=.062,right=.966,bottom=.18,top=.903,wspace=.32)
    colors=['#275089','#387dc1','#14908b','#7ba462','#d8a038','#e7754c','#cb455e','#865078','#121415']
    markers='os^v><x+D'
    a.axhline(0,ls='--',color='#515968',lw=.85)
    for j,g in enumerate([*gaps,None]):
        q=ref if g is None else fixed[fixed.initial_gap_label_A==g]
        for ax,col,sd in ((a,'NVT_global_Pzz_GPa','Pzz_seed_SD'),(b,'R_m2K_GW','R_seed_SD')):
            ax.errorbar(T,q[col],q[sd],label=r'Free $z$' if g is None else f'{g:.1f} Å',
                        c=colors[j],marker=markers[j],ls='-.' if g is None else '-',ms=3.25 if g is not None else 4,
                        capsize=1.65,capthick=.62,elinewidth=.64,lw=1 if g is not None else 1.46,mew=.75)
    a.set(ylabel=r'Global $P_{zz}$ (GPa)',ylim=(-3,7.5),yticks=np.arange(-2,7,2))
    b.set(ylabel=r'ITR (m$^2$ K GW$^{-1}$)',ylim=(.66,1.012),yticks=[.7,.8,.9,1])
    b.legend(ncol=3,fontsize=8.6,columnspacing=.78,borderpad=.04,labelspacing=.18,handletextpad=.32,handlelength=1.72,loc='lower left')
    for ax in (a,b):ax.set(xticks=T,xlim=(240,460))
    cm=LinearSegmentedColormap.from_list('change',['#375982','#bbcfd9','#faf9f4','#e1b7b6','#a34960'])
    mat=c.imshow(rel,aspect='auto',norm=Normalize(-8,8),cmap=cm)
    c.set(yticks=range(len(gaps)),yticklabels=[f'{g:.1f}' for g in gaps],xticks=range(len(T)),xticklabels=T,ylabel='Initial plane gap (Å)')
    c.tick_params(length=0,pad=4)
    c.set_xticks(np.arange(.5,5,1),minor=True)
    c.set_yticks(np.arange(.5,8,1),minor=True)
    c.grid(which='minor',color='white',lw=.58)
    c.tick_params(which='minor',length=0)
    npos=(fixed.NVT_global_Pzz_GPa.to_numpy().reshape(rel.shape)>0).sum(axis=0)
    c.stairs(npos-.5,np.arange(6)-.5,baseline=None,color='black',lw=1.45,ls='--')
    for (j,i),x in np.ndenumerate(rel):
        lbl=(f'{x:+.2f}' if abs(x)<.1 else f'{x:+.1f}').replace('-','−')+'%'
        c.text(i,j,lbl,ha='center',va='center',color='white' if abs(x)>5.7 else '#151515',fontsize=9)
    cb=fig.colorbar(mat,ax=c,fraction=.055,pad=.036,aspect=18,ticks=[-8,-4,0,4,8])
    cb.ax.set_ylabel(r'$\Delta R/R_{\mathrm{free}}$ (%)')
    cb.ax.tick_params(labelsize=9.1)
    for j,ax in enumerate((a,b,c)):
        ax.set_xlabel(r'Nominal temperature, $T_0$ (K)')
        tag(ax,j,-.158,1.008)
    save(fig,10,folder)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=ROOT/'plots')
    args=p.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    for f in (size_scan,free_end,overlap,spectral,pressure):f(args.output)
