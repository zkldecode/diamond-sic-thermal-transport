"""Thermal jump and power fits, mechanical observables, and paired seed statistics."""
import csv
import json
import math
import statistics as st
from pathlib import Path

DT = 0.0005
HEAT_UNIT = 16021.76634  # (eV/ps)/A^2 -> GW/m^2
METRICS = ('R_m2K_GW', 'gap_NEMD_tail_A', 'traction_NEMD_tail_GPa', 'Pzz_NVT_tail_GPa',
           'Pzz_NEMD_tail_GPa', 'gap_NPT_tail_A', 'traction_NPT_tail_GPa')


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def csvout(path, rows, columns=None):
    rows = list(rows)
    keys = columns or list(dict.fromkeys(k for row in rows for k in row))
    tmp = path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=keys,extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def numeric(path, width):
    values = []
    with path.open() as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith('#'):
                x = [float(v) for v in line.split()]
                if len(x)!=width or not all(map(math.isfinite,x)):
                    raise ValueError('Invalid row in '+str(path))
                values.append(x)
    if not values:
        raise ValueError('No numerical rows in '+str(path))
    return values


def monitor(path, start, duration, freq):
    all_rows = numeric(path,16)
    header = [l[2:].split() for l in path.read_text().splitlines() if l.startswith('# Step ')][0]
    if [r[0] for r in all_rows] != list(range(start+freq,start+duration+1,freq)):
        raise ValueError('Incomplete block sampling in '+str(path))
    return [dict(zip(header,r)) for r in all_rows]


def profiles(path):
    lines = (l.split() for l in path.read_text().splitlines() if l.strip() and not l.startswith('#'))
    blocks = []
    for header in lines:
        if len(header)!=3 or int(header[1])!=40:
            raise ValueError('Expected a 40-bin profile in '+str(path))
        rows = [list(map(float,next(lines))) for _ in range(int(header[1]))]
        if any(len(r)!=4 or not all(map(math.isfinite,r)) or r[0]!=i for i,r in enumerate(rows,1)):
            raise ValueError('Invalid profile rows in '+str(path))
        blocks.append((int(header[0]),rows))
    return blocks


def fit(x,y):
    if len(x)<2 or len(x)!=len(y):
        raise ValueError('A linear fit needs two distinct abscissas')
    xm,ym = st.mean(x),st.mean(y)
    xx=sum((v-xm)**2 for v in x)
    if xx<=0:
        raise ValueError('Constant abscissa in fit')
    slope=sum((a-xm)*(b-ym) for a,b in zip(x,y))/xx
    intercept=ym-slope*xm
    yy=sum((v-ym)**2 for v in y)
    r2=1.-sum((b-intercept-slope*a)**2 for a,b in zip(x,y))/yy if yy else None
    return slope,intercept,r2


def power(samples,area):
    times=[x[1] for x in samples]
    hot,_,rh=fit(times,[x[2] for x in samples])
    cold,_,rc=fit(times,[-x[3] for x in samples])
    return hot,cold,0.5*(hot+cold)*HEAT_UNIT/area,rh,rc


def analyze(work,job,cfg):
    npt,nvt,relax,prod,fr,block = (cfg[k] for k in ('npt','nvt','relax','production','outfreq','block'))
    eq=monitor(work/'npt.dat',0,npt,fr)
    nvtrows=monitor(work/'nvt.dat',npt,nvt,fr)
    bias=monitor(work/'establish.dat',0,relax,fr)
    traj=monitor(work/'production.dat',relax,prod,fr)
    e=numeric(work/'energy.dat',7)
    if [v[0] for v in e] != list(range(relax,relax+prod+1,fr)) or any(
            abs(v[1]-(v[0]-relax)*DT)>1e-7 for v in e):
        raise ValueError('Bath tallies are missing production endpoints or samples')
    g=dict((a,float(b)) for a,b in (l.split() for l in (work/'geometry.dat').read_text().splitlines()
                                      if l.strip() and not l.startswith('#')))
    tail=lambda rows: rows[len(rows)//2:]
    avg=lambda rows,k: st.mean(v[k] for v in rows)
    pseries=numeric(work/'nvt_pressure.dat',3)
    nvt_tail=[r for r in pseries if npt+nvt/2<=r[0]<=npt+nvt]
    if [r[0] for r in nvt_tail]!=list(range(npt+nvt//2,npt+nvt+1,cfg['thermofreq'])):
        raise ValueError('Incomplete NVT pressure series')
    nve=numeric(work/'nve_energy.dat',3)
    if nve[0][0]!=0 or nve[-1][0]!=cfg['nve']:
        raise ValueError('Incomplete NVE diagnostic')
    initial=(work/'initial_contact.txt').read_text().split()
    ini=dict(zip(initial[::2],map(float,initial[1::2])))
    probe_values=[r['contact_fraction'] for r in bias if r['Step']<=cfg['probe']]
    result=dict(**job,**ini,status='ok',R_m2K_GW=None,T0_K=300,
                area_A2=g['area_A2'],gap_NPT_tail_A=avg(tail(eq),'gap_A'),
                traction_NPT_tail_GPa=avg(tail(eq),'traction_GPa'),
                gap_NVT_tail_A=avg(tail(nvtrows),'gap_A'),
                Pzz_NVT_tail_GPa=st.mean(x[1] for x in nvt_tail),
                gap_NEMD_tail_A=avg(tail(traj),'gap_A'),
                traction_NEMD_tail_GPa=avg(tail(traj),'traction_GPa'),
                Pzz_NEMD_tail_GPa=avg(tail(traj),'Pzz_thermo_GPa'),
                Pzz_all_NEMD_tail_GPa=avg(tail(traj),'Pzz_all_GPa'),
                contact_probe_fraction=st.mean(probe_values),
                contact_production_fraction=avg(traj,'contact_fraction'),
                CSi_pairs_NEMD=avg(traj,'nCSi'),CC_pairs_NEMD=avg(traj,'nCC'),
                mean_abs_Fz_closure_eV_A=avg(traj,'abs_Fz_residual_eV_A'),
                NVE_drift_eV_atom=(nve[-1][2]-nve[0][2])/13940)
    if job['model']=='tersoff':
        if all(r['contact_fraction']==0 for r in traj):
            result['status']='no_sampled_contact'
        elif any(r['contact_fraction']<1-1e-9 for r in traj):
            result['status']='intermittent_contact'
    area=g['area_A2']
    hot,cold,flux,rh,rc=power(e,area)
    result.update(hot_eV_ps=hot,cold_removed_eV_ps=cold,J_GW_m2=flux,
                  hot_power_R2=rh,cold_power_R2=rc,
                  imbalance_pct=200*abs(hot-cold)/(abs(hot)+abs(cold)) if hot or cold else None)
    data=profiles(work/'profile.dat')
    if [x[0] for x in data]!=list(range(relax+block,relax+prod+1,block)) or len(data)!=5:
        raise ValueError('Five complete production profiles are required')
    free=job['case']=='free'
    margin=10.0 if free else 5.0
    blocks=[]
    for step,profile in data:
        win=[r for r in traj if step-block<r['Step']<=step]
        es=[r for r in e if step-block<=r[0]<=step]
        zi=avg(win,'plane_center_A') if free else st.mean(r[4] for r in es if r[0]>step-block)
        bl=avg(win,'lower_bath_max_A') if free else g['BL2_A']
        br=avg(win,'upper_bath_min_A') if free else g['BR1_A']
        left,right=[],[]
        for _,coord,count,temp in profile:
            z=coord if free else g['zlo_A']+coord*(g['zhi_A']-g['zlo_A'])
            if count>0 and bl+margin<=z<=zi-10.: left.append((z-zi,temp))
            if count>0 and zi+10.<=z<=br-margin: right.append((z-zi,temp))
        bh,bc,bj,_,_=power(es,area)
        jump=None
        if min(len(left),len(right))>=3:
            jump=fit(*zip(*left))[1]-fit(*zip(*right))[1]
        blocks.append(dict(end_ps=(step-relax)*DT,SiC_bins=len(left),diamond_bins=len(right),
                           center_A=zi,hot_eV_ps=bh,cold_removed_eV_ps=bc,J_GW_m2=bj,deltaT_K=jump,
                           gap_A=avg(win,'gap_A'),traction_GPa=avg(win,'traction_GPa'),
                           contact_fraction=avg(win,'contact_fraction')))
    jumps=[r['deltaT_K'] for r in blocks if r['deltaT_K'] is not None]
    if len(jumps)==5:
        result['deltaT_K']=st.mean(jumps)
    if result['status']=='ok':
        if len(jumps)!=5:
            result['status']='insufficient_fit_bins'
        elif min(hot,cold,st.mean(jumps))<=0:
            result['status']='unresolved_heat_flow'
        else:
            result['R_m2K_GW']=st.mean(jumps)/flux
            th,tc,tj,_,_=power([r for r in e if r[0]>=relax+2*block],area)
            result['R_last_three_blocks_m2K_GW']=st.mean(jumps[-3:])/tj if min(th,tc)>0 else None
    for b in blocks:
        valid=result['status']=='ok' and b['deltaT_K'] is not None and min(b['hot_eV_ps'],b['cold_removed_eV_ps'])>0
        b['R_m2K_GW']=b['deltaT_K']/b['J_GW_m2'] if valid else None
    csvout(work/'blocks.csv',blocks)
    return result


def collect(campaign,jobs):
    seeds=[]
    for j in jobs:
        case_dir=campaign/j['model']/j['case']/('seed'+str(j['replicate']))
        path=case_dir/'result.json'
        if path.exists():
            data=json.loads(path.read_text())
            if any(data.get(k)!=v for k,v in j.items()):
                raise ValueError('Result metadata mismatch in '+str(path))
            seeds.append(data)
        else:
            seeds.append(dict(**j,status='failed_or_incomplete' if case_dir.exists() else 'missing'))
    csvout(campaign/'seed_results.csv',seeds)
    groups={}
    for r in seeds:
        groups.setdefault((r['case'],r['model']),{})[r['replicate']]=r
    ref_path=Path(__file__).resolve().parents[1]/'reference/archived_morse_R_300K.csv'
    reference={r['case']:float(r['R_mean_m2K_GW']) for r in table(ref_path)}
    summary=[]
    for (case,model),runs in groups.items():
        row=dict(case=case,model=model,n_expected=3,n_finished=sum('area_A2' in r for r in runs.values()),
                 n_valid_R=sum(r.get('R_m2K_GW') is not None for r in runs.values()))
        for k in METRICS:
            v=[r[k] for r in runs.values() if r.get(k) is not None]
            row[k+'_mean']=st.mean(v) if len(v)==3 else None
            row[k+'_seed_SD']=st.stdev(v) if len(v)==3 else None
        row['archived_morse_R_mean_m2K_GW']=reference[case]
        R=row['R_m2K_GW_mean']
        row['R_mean_minus_archived_morse_m2K_GW']=R-reference[case] if R is not None else None
        summary.append(row)
    csvout(campaign/'summary_by_model.csv',summary)
    paired=[]
    for case in dict.fromkeys(j['case'] for j in jobs):
        if (case,'morse') not in groups or (case,'tersoff') not in groups:
            continue
        for k in METRICS:
            d=[]
            row=dict(case=case,metric=k)
            for n in (1,2,3):
                a=groups[case,'morse'][n].get(k);b=groups[case,'tersoff'][n].get(k)
                v=None if a is None or b is None else b-a
                row['seed'+str(n)]=v
                if v is not None: d.append(v)
            row.update(n_pairs=len(d),tersoff_minus_morse_mean=st.mean(d) if len(d)==3 else None,
                       paired_seed_SD=st.stdev(d) if len(d)==3 else None)
            paired.append(row)
    csvout(campaign/'paired_difference.csv',paired,
           ['case','metric','seed1','seed2','seed3','n_pairs','tersoff_minus_morse_mean','paired_seed_SD'])
    return seeds
