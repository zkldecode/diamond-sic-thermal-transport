#!/usr/bin/env python3
"""Numerical functions retained from the version-7 comparison analysis. No MD is performed."""
import argparse, csv, hashlib, json, re, tempfile, zipfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def save_figure(fig, path):
    """Write complete figure bytes atomically and validate PNG encoding."""
    from io import BytesIO
    from PIL import Image
    buffer = BytesIO()
    fig.savefig(buffer, format=path.suffix.lstrip('.'))
    payload = buffer.getvalue()
    if path.suffix == '.png':
        with Image.open(BytesIO(payload)) as im:
            im.load()
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_bytes(payload)
    assert temporary.read_bytes() == payload
    temporary.replace(path)


def geo(path):
    return {s.split()[0]:float(s.split()[1]) for s in path.read_text().splitlines()
            if s.strip() and not s.startswith('#')}


def profiles(path):
    lines=[s.split() for s in path.read_text().splitlines() if s.strip() and not s.startswith('#')]
    result=[]; i=0
    while i<len(lines):
        step,n,_=lines[i]; n=int(n)
        a=np.array(lines[i+1:i+1+n],float)
        assert a.shape==(n,4)
        result.append((int(step),a)); i+=n+1
    return result


def atoms(path):
    lines=path.read_text().splitlines(); start=next(i for i,s in enumerate(lines) if s.startswith('Atoms'))+1
    rows=[]
    for s in lines[start:]:
        if not s.strip(): continue
        if s.strip()[0].isalpha(): break
        rows.append([float(v) for v in s.split()[:5]])
    a=np.array(rows); return a[np.argsort(a[:,0])]


def thermo(path):
    tables=[]; h=None; rows=[]
    for s in path.read_text().splitlines():
        w=s.split()
        if w[:1]==['Step']:
            if rows: tables.append((h,np.array(rows)))
            h=w; rows=[]
        elif s.startswith('Loop time'):
            if rows: tables.append((h,np.array(rows)))
            h=None; rows=[]
        elif h and len(w)==len(h):
            try: vals=list(map(float,w))
            except ValueError: continue
            rows.append(vals)
    if rows: tables.append((h,np.array(rows)))
    return tables


def fit(x,y):
    c=np.polyfit(x,y,1); residual=np.sum((y-np.polyval(c,x))**2)
    return c, float(1-residual/np.sum((y-y.mean())**2))


def csvwrite(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def analyze(path,label,T,free=False):
    g=geo(path/'geometry.dat'); e=np.loadtxt(path/'Ener_equ.dat')
    p=profiles(path/'temp_equ.dat'); assert len(p)==5 and p[-1][0]==1000000
    assert e[0,1]==0 and e[-1,1]==250
    header=(path/'Ener_equ.dat').read_text().splitlines()[0]
    hot=e[:,2] if 'Q_hot_to_atoms_eV' in header else -e[:,2]
    cold=-e[:,3] if 'Q_hot_to_atoms_eV' in header else e[:,3]
    hot=hot-hot[0];cold=cold-cold[0]; time=e[:,1]
    ch,rh=fit(time,hot);cc,rc=fit(time,cold)
    assert ch[0]>0 and cc[0]>0
    J=(ch[0]+cc[0])/2*16021.76634/g['area_A2']
    monitor=None;mh=None
    if free:
        mh=next(s[2:].split() for s in (path/'interface_production.dat').read_text().splitlines() if s.startswith('# Step '))
        monitor=np.loadtxt(path/'interface_production.dat')
    block_context=[]
    for step,a in p:
        z=a[:,1] if g.get('profile_coordinates_A') else g['zlo_A']+a[:,1]*(g['zhi_A']-g['zlo_A'])
        if free:
            m=(monitor[:,0]>step-100000)&(monitor[:,0]<=step)
            vals=monitor[m].mean(axis=0)
            zi=vals[mh.index('PlaneCenter_A')];bl=vals[mh.index('LowerBathMax_A')];br=vals[mh.index('UpperBathMin_A')]
        else:
            m=(e[:,0]>step-100000)&(e[:,0]<=step)
            zi=e[m,7].mean() if e.shape[1]>=8 else g['interface_center_A']
            bl=g['BL2_A'];br=g['BR1_A']
        block_context.append((step,a,z,zi,bl,br))
    def transport(exclude=10,margin=5,last=5):
        rows=[];ctx=block_context[-last:];from_ps=(5-last)*50
        for step,a,z,zi,bl,br in ctx:
            lo=(a[:,2]>0)&(z>=bl+margin)&(z<=zi-exclude)
            hi=(a[:,2]>0)&(z>=zi+exclude)&(z<=br-margin)
            assert lo.sum()>=3 and hi.sum()>=3
            cf1=np.polyfit(z[lo]-zi,a[lo,3],1);cf2=np.polyfit(z[hi]-zi,a[hi,3],1)
            jump=cf1[1]-cf2[1]
            end=(step-500000)*.0005;start=end-50
            m=(time>=start)&(time<=end)
            cbh,_=fit(time[m],hot[m]);cbc,_=fit(time[m],cold[m])
            jb=(cbh[0]+cbc[0])/2*16021.76634/g['area_A2']
            rows.append(dict(dataset=label,T_K=T,start_ps=start,end_ps=end,interface_center_A=zi,
                             deltaT_K=jump,J_GW_m2=jb,R_m2K_GW=jump/jb,SiC_fit_bins=int(lo.sum()),
                             diamond_fit_bins=int(hi.sum()),SiC_slope_K_A=cf1[0],diamond_slope_K_A=cf2[0],
                             T_SiC_interface_K=cf1[1],T_diamond_interface_K=cf2[1]))
        m=time>=from_ps;h,_=fit(time[m],hot[m]);c,_=fit(time[m],cold[m])
        flux=(h[0]+c[0])/2*16021.76634/g['area_A2']
        return dict(R_m2K_GW=float(np.mean([r['deltaT_K'] for r in rows])/flux),
                    R_block_SD=float(np.std([r['R_m2K_GW'] for r in rows],ddof=1)),
                    deltaT_K=float(np.mean([r['deltaT_K'] for r in rows])),J_GW_m2=flux),rows
    result,blocks=transport();tail,_=transport(last=3)
    result.update(dataset=label,T_K=T,area_A2=g['area_A2'],hot_power_eV_ps=ch[0],cold_power_eV_ps=cc[0],
                  power_imbalance_percent=abs(ch[0]-cc[0])/((ch[0]+cc[0])/2)*100,
                  hot_R2=rh,cold_R2=rc,R_last150ps=tail['R_m2K_GW'])
    sensitivity=[]
    for ex in [7.5,10,15]:
        for margin in [5,10]:
            r,_=transport(ex,margin)
            sensitivity.append(dict(dataset=label,T_K=T,interface_exclusion_A=ex,bath_margin_A=margin,R_m2K_GW=r['R_m2K_GW']))
    result['R_window_min']=min(r['R_m2K_GW'] for r in sensitivity)
    result['R_window_max']=max(r['R_m2K_GW'] for r in sensitivity)
    if (path/'itr_result.json').exists():
        stored=json.loads((path/'itr_result.json').read_text());result['native_R_m2K_GW']=stored['ITR_m2K_per_GW']
        assert abs(ch[0]-stored['Qhot_slope_eV_per_ps'])<1e-9
        assert abs(-cc[0]-stored['Qcold_slope_eV_per_ps'])<1e-9
    original=atoms(path/'20nm.morse.data');sic=original[:,1]!=1;dia=original[:,1]==1
    ps=sic&(original[:,4]>=original[sic,4].max()-.2)
    pd=dia&(original[:,4]<=original[dia,4].min()+.2)
    result['initial_gap_A']=original[dia,4].min()-original[sic,4].max()
    result['SiC_plane_atoms']=int(ps.sum());result['diamond_plane_atoms']=int(pd.sum())
    snapshots=[]
    missing_snapshots=[]
    for filename in ['20nm.morse.data','data.equi','data.after_npt','data.after_nvt','data.pre_nemd','data.equil2','data.final','data.equi1']:
        if not (path/filename).exists():
            missing_snapshots.append(filename)
            continue
        a=atoms(path/filename);assert np.array_equal(a[:,:2],original[:,:2])
        mean_gap=a[pd,4].mean()-a[ps,4].mean()
        snapshots.append(dict(dataset=label,T_K=T,snapshot=filename,plane_mean_gap_A=mean_gap,
                              extreme_gap_A=a[dia,4].min()-a[sic,4].max()))
        if filename=='data.equil2':result['production_end_plane_gap_A']=mean_gap
    result['missing_snapshots']=';'.join(missing_snapshots)
    pt=[(h,a) for h,a in thermo(path/'log.nemd') if 'Pzz' in h and len(a)>=100]
    assert len(pt)==2
    pressures=[]
    for stage,(h,a) in zip(['NPT','NVT'],pt):
        x=a[len(a)//2:,h.index('Pzz')]/10000
        row=dict(dataset=label,T_K=T,stage=stage,Pzz_GPa=float(x.mean()),Pzz_SD_GPa=float(x.std(ddof=1)),points=len(x))
        pressures.append(row);result[stage+'_Pzz_GPa']=row['Pzz_GPa']
    nve=np.loadtxt(path/'NVE_energy.dat');result['NVE_end_minus_start_eV']=(nve[-1,1]-nve[0,1])
    result['NVE_drift_eV_per_all_atom']=result['NVE_end_minus_start_eV']/len(original)
    if free:
        for key in ['PlaneGap_A','Pnormal_GPa','EndSpan_A']:
            v=monitor[len(monitor)//2:,mh.index(key)]
            result['production_tail_'+key]=float(v.mean());result['production_tail_SD_'+key]=float(v.std(ddof=1))
    plotting={'profiles':block_context,'blocks':blocks,'energy':(time,hot,cold)}
    return result,blocks,snapshots,pressures,sensitivity,plotting

