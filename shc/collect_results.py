#!/usr/bin/env python3
"""Collect the 11-case single-seed campaign; report missing results explicitly."""
import argparse
import csv
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--smooth-THz',type=float,default=0.5,help='Display-only Gaussian standard deviation')
    parser.add_argument('--require-complete',action='store_true')
    args=parser.parse_args();root=args.root.resolve();out=root/'results';out.mkdir(exist_ok=True)
    with (root/'collection.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return collect(root,out,args)


def collect(root,out,args):
    manifest=json.loads((root/'manifest.json').read_text())
    records=[];spectra={};summaries={};missing=[]
    for item in manifest:
        name=item['name'];case=root/'cases'/name
        required=['summary.json','spectral_conductance.csv','band_contributions.csv']
        absent=[f for f in required if not (case/f).exists()]
        if absent:
            missing.append(name)
            records.append(dict(case_name=name,status='MISSING',detail='Missing '+', '.join(absent)))
            continue
        s=json.loads((case/'summary.json').read_text());summaries[name]=s
        records.append({k:v for k,v in s.items() if isinstance(v,(str,int,float))})
        spectra[name]=np.genfromtxt(case/'spectral_conductance.csv',delimiter=',',names=True)
    fields=list(dict.fromkeys(k for row in records for k in row))
    with (out/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fields);writer.writeheader();writer.writerows(records)
    status=dict(expected_cases=len(manifest),available_cases=len(spectra),missing_cases=missing,
                review_closure_cases=[name for name,s in summaries.items() if s.get('status')=='REVIEW_CLOSURE'],
                complete=not missing,generated_at=datetime.now(timezone.utc).isoformat(),
                uncertainty='Within-trajectory time-block SD; one velocity seed')
    (out/'collection_status.json').write_text(json.dumps(status,indent=2)+'\n')
    if not spectra:
        print('No completed analyses. See results/summary.csv and logs/.')
        return 2 if args.require_complete else 0
    plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],
        'font.size':14,'axes.labelsize':15,'legend.fontsize':11,'axes.linewidth':1.1})
    temp_colors={250:'#2878B5',300:'#299D8F',350:'#E69F00',450:'#C13E48'}
    gap_colors={0.8:'#2878B5',2.4:'#E69F00',3.6:'#C13E48'}
    def smooth(f,y):
        return gaussian_filter1d(y,args.smooth_THz/(f[1]-f[0]),mode='nearest') if args.smooth_THz>0 else y
    def difference(name,reference,filename):
        d,b=spectra[name],spectra[reference];freq=d['frequency_THz']
        if not np.array_equal(freq,b['frequency_THz']):raise ValueError('Different frequency grids: '+name+' vs '+reference)
        result=np.c_[freq,d['g_total_GW_m2_K_THz']-b['g_total_GW_m2_K_THz'],
                     d['g_z']-b['g_z'],d['g_xy']-b['g_xy'],
                     d['G_cumulative_GW_m2_K']-b['G_cumulative_GW_m2_K']]
        np.savetxt(out/filename,result,delimiter=',',comments='',
            header='frequency_THz,delta_g_GW_m2_K_THz,delta_g_z,delta_g_xy,delta_G_cumulative_GW_m2_K')
        return result
    def decorate(ax,label):
        ax.set_xlim(0,50);ax.set_xlabel('Frequency (THz)')
        ax.text(-0.12,1.04,label,transform=ax.transAxes)
        handles,labels=ax.get_legend_handles_labels()
        if labels:ax.legend(frameon=False,loc='best')
        ax.tick_params(direction='in',top=True,right=True)
    def save(fig,name):
        fig.savefig(out/(name+'.png'),dpi=600)
        fig.savefig(out/(name+'.pdf'));plt.close(fig)
    glabel=r'$g(f)$ (GW m$^{-2}$ K$^{-1}$ THz$^{-1}$)'
    dlabel=r'$\Delta g(f)$ (GW m$^{-2}$ K$^{-1}$ THz$^{-1}$)'
    fig,axs=plt.subplots(3,2,figsize=(12,12.5),constrained_layout=True)
    for t,color in temp_colors.items():
        name=f'FreeZ_T{t}K_seed1'
        if name not in spectra:continue
        d=spectra[name];freq=d['frequency_THz']
        axs[0,0].plot(freq,smooth(freq,d['g_total_GW_m2_K_THz']),color=color,label=f'{t} K')
        axs[0,1].plot(freq,d['G_cumulative_GW_m2_K'],color=color,label=f'{t} K')
    axs[0,0].set_ylabel(glabel)
    axs[0,1].set_ylabel(r'$G_{\mathrm{cum}}$ (GW m$^{-2}$ K$^{-1}$)')
    for ax,t in zip((axs[1,0],axs[1,1],axs[2,0]),(250,300,450)):
        reference=f'FreeZ_T{t}K_seed1'
        if reference in spectra:
            for gap,color in gap_colors.items():
                name=f'FixedZ_T{t}K_d{gap:.1f}A_seed1'.replace('.','p')
                if name not in spectra:continue
                diff=difference(name,reference,f'delta_{name}_minus_FreeZ.csv')
                ax.plot(diff[:,0],smooth(diff[:,0],diff[:,1]),color=color,label=f'{gap:.1f} '+r'$\AA$')
        ax.axhline(0,color='0.5',lw=0.8);ax.set_ylabel(dlabel)
        ax.text(0.97,0.95,f'{t} K',ha='right',va='top',transform=ax.transAxes)
    for lo,hi in [(250,300),(300,350),(350,450),(250,450)]:
        reference,name=f'FreeZ_T{lo}K_seed1',f'FreeZ_T{hi}K_seed1'
        if reference in spectra and name in spectra:
            diff=difference(name,reference,f'delta_temperature_FreeZ_{hi}_minus_{lo}.csv')
            if (lo,hi)==(350,450):
                for col,color,label in [(1,'#333333','Total'),(2,'#C13E48',r'$z$'),(3,'#2878B5',r'$x+y$')]:
                    axs[2,1].plot(diff[:,0],smooth(diff[:,0],diff[:,col]),color=color,label=label)
    axs[2,1].axhline(0,color='0.5',lw=0.8);axs[2,1].set_ylabel(dlabel)
    axs[2,1].text(0.97,0.95,'Free z: 450 K - 350 K',ha='right',va='top',transform=axs[2,1].transAxes)
    for i,ax in enumerate(axs.flat):decorate(ax,f'({chr(97+i)})')
    save(fig,'SHC_comparison')
    fig,axes=plt.subplots(1,3,figsize=(16,4.5),constrained_layout=True)
    for i,(ax,t) in enumerate(zip(axes,(250,300,450))):
        reference=f'FreeZ_T{t}K_seed1'
        if reference in spectra:
            d=spectra[reference];freq=d['frequency_THz']
            ax.plot(freq,smooth(freq,d['g_total_GW_m2_K_THz']),color='0.2',ls='--',label='Free z')
        for gap,color in gap_colors.items():
            name=f'FixedZ_T{t}K_d{gap:.1f}A_seed1'.replace('.','p')
            if name in spectra:
                d=spectra[name];freq=d['frequency_THz']
                ax.plot(freq,smooth(freq,d['g_total_GW_m2_K_THz']),color=color,label=f'{gap:.1f} '+r'$\AA$')
        ax.set_ylabel(glabel);ax.text(0.97,0.95,f'{t} K',ha='right',va='top',transform=ax.transAxes)
        decorate(ax,f'({chr(97+i)})')
        low=f'FixedZ_T{t}K_d0p8A_seed1'
        for gap in (2.4,3.6):
            name=f'FixedZ_T{t}K_d{gap:.1f}A_seed1'.replace('.','p')
            if low in spectra and name in spectra:
                difference(name,low,f'delta_{name}_minus_d0p8A.csv')
    save(fig,'SHC_fixed_absolute')
    for source,destination in [('band_contributions.csv','all_band_contributions.csv'),
                               ('focus_band_contributions.csv','all_focus_band_contributions.csv')]:
        rows=[]
        for name in spectra:
            path=root/'cases'/name/source
            if not path.exists():continue
            data=np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True))
            for row in data:rows.append([name]+[float(row[k]) for k in data.dtype.names])
        with (out/destination).open('w',newline='') as f:
            writer=csv.writer(f);writer.writerow(['case','low_THz','high_THz','G_GW_m2_K','time_block_SD']);writer.writerows(rows)
    print(f'Collected {len(spectra)}/{len(manifest)} cases into {out}')
    if missing:print('Incomplete cases: '+', '.join(missing))
    if status['review_closure_cases']:print('Check closure/convergence: '+', '.join(status['review_closure_cases']))
    return 2 if missing and args.require_complete else 0

if __name__=='__main__':raise SystemExit(main())
