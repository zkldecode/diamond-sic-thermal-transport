"""Recalculate the Fig. 5 tables from the archived fixed-end outputs with NumPy."""
import argparse
import csv
import io
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np

ORDER = ['A1x1_L10nm','A1x1_L20nm','A1x1_L30nm','A1x1_L40nm',
         'Ahalf_L20nm','A1x2_L20nm','A2x1_L20nm','A2x2_L20nm']
AREA_ORDER = ['Ahalf_L20nm','A1x1_L20nm','A1x2_L20nm','A2x1_L20nm','A2x2_L20nm']
LENGTH_ORDER = ORDER[:4]
EV_PS_A2_TO_GW_M2 = 16021.76634
EV_A2_TO_J_M2 = 16.02176634

def read_case(base, name):
    files = ['settings.json','geometry.dat','temp_equ.dat','temp_relax.dat',
             'Ener_equ.dat','Ener_equ0.dat','in.lammps','groups.inc']
    if (base/name).is_dir():
        return {f:(base/name/f).read_text() for f in files}
    matches = sorted(base.glob(name+'*.zip'))
    if len(matches)!=1:
        raise ValueError(f'Expected one archive for {name}, found {matches}')
    with ZipFile(matches[0]) as z:
        return {f:z.read(f).decode() for f in files}

def parse_profiles(s):
    lines=[l.split() for l in s.splitlines() if l.strip() and not l.startswith('#')]
    profiles=[];i=0
    while i<len(lines):
        step,n,total=map(float,lines[i]);n=int(n)
        a=np.array(lines[i+1:i+1+n],float)
        assert a.shape==(n,4)
        assert np.isclose(a[:,2].sum(),total,atol=.02)
        profiles.append((int(step),a));i+=n+1
    return profiles

def fit_line(x,y):
    p=np.polyfit(x,y,1)
    pred=np.polyval(p,x)
    ss=np.sum((y-y.mean())**2)
    return p, 1-np.sum((y-pred)**2)/ss if ss>0 else np.nan

def masks(z,g,excluded=10.,bath_buffer=5.):
    zi=g['interface_center_A']
    left=(z>=g['BL2_A']+bath_buffer)&(z<=zi-excluded)
    right=(z>=zi+excluded)&(z<=g['BR1_A']-bath_buffer)
    if min(left.sum(),right.sum())<3:
        raise ValueError('Fewer than three bulk bins in one fit window')
    return left,right

def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def analyze(base,out):
    all_blocks=[];summary=[];profile_rows=[];energy_rows=[];sensitivity=[];cases={}
    for name in ORDER:
        raw=read_case(base,name)
        dest=out/'raw_inputs'/name;dest.mkdir(parents=True,exist_ok=True)
        for fn,s in raw.items(): (dest/fn).write_text(s)
        settings=json.loads(raw['settings.json'])
        g={l.split()[0]:float(l.split()[1]) for l in raw['geometry.dat'].splitlines() if l and not l.startswith('#')}
        ps=parse_profiles(raw['temp_equ.dat'])
        assert len(ps)==5
        es=np.loadtxt(io.StringIO(raw['Ener_equ.dat']))
        assert np.all(np.diff(es[:,1])>0)
        z=g['zlo_A']+ps[0][1][:,1]*(g['zhi_A']-g['zlo_A'])
        zi=g['interface_center_A'];left,right=masks(z,g)
        area=g['area_A2']
        assert np.isclose(area,g['lx_A']*g['ly_A'])
        Ts=np.array([p[1][:,3] for p in ps]);counts=np.array([p[1][:,2] for p in ps])
        blocks=[]
        for k,(step,arr) in enumerate(ps):
            end=(step-settings['relax_steps'])*settings['dt_ps']
            start=end-settings['profile_nfreq']*settings['dt_ps']
            sel=(es[:,1]>=start-1e-8)&(es[:,1]<=end+1e-8)
            assert sel.sum()==11
            ph,rh=fit_line(es[sel,1],es[sel,2]);pc,rc=fit_line(es[sel,1],es[sel,3])
            assert ph[0]<0 and pc[0]>0
            jh=abs(ph[0])/area*EV_PS_A2_TO_GW_M2
            jc=abs(pc[0])/area*EV_PS_A2_TO_GW_M2
            j=(jh+jc)/2
            lp,l_r2=fit_line(z[left]-zi,arr[left,3]);rp,r_r2=fit_line(z[right]-zi,arr[right,3])
            dt=lp[1]-rp[1]
            b=dict(case=name,block=k+1,start_ps=start,end_ps=end,mid_ps=(start+end)/2,
                   delta_T_K=dt,J_hot_GW_m2=jh,J_cold_GW_m2=jc,J_mean_GW_m2=j,
                   R_m2K_GW=dt/j,hot_cold_imbalance_pct=100*abs(jh-jc)/j,
                   hot_energy_fit_R2=rh,cold_energy_fit_R2=rc,
                   SiC_gradient_K_nm=lp[0]*10,diamond_gradient_K_nm=rp[0]*10,
                   SiC_T_at_interface_K=lp[1],diamond_T_at_interface_K=rp[1],
                   SiC_temperature_fit_R2=l_r2,diamond_temperature_fit_R2=r_r2)
            blocks.append(b);all_blocks.append(b)
        meanT=Ts.mean(axis=0);sdT=Ts.std(axis=0,ddof=1)
        for k,(step,arr) in enumerate(ps):
            for j in range(len(z)):
                profile_rows.append(dict(case=name,block=k+1,end_ps=blocks[k]['end_ps'],
                    bin=int(arr[j,0]),z_nm=z[j]/10,z_minus_interface_nm=(z[j]-zi)/10,
                    T_K=arr[j,3],Ncount=arr[j,2],T_mean_K=meanT[j],T_SD_K=sdT[j],
                    fit_region='SiC' if left[j] else ('diamond' if right[j] else 'excluded')))
        # Subtract production t=0 offsets before interpreting the energy tally.
        qh=-(es[:,2]-es[0,2])*EV_A2_TO_J_M2/area
        qc=-(es[:,3]-es[0,3])*EV_A2_TO_J_M2/area
        for t,h,c in zip(es[:,1],qh,qc):
            energy_rows.append(dict(case=name,time_ps=t,Q_hot_into_system_J_m2=h,
                                   Q_cold_into_system_J_m2=c,Q_through_J_m2=(h-c)/2))
        vals=lambda key:np.array([b[key] for b in blocks])
        r=vals('R_m2K_GW');j=vals('J_mean_GW_m2');dt=vals('delta_T_K')
        ph,_=fit_line(es[:,1],es[:,2]);pc,_=fit_line(es[:,1],es[:,3])
        jfull=(abs(ph[0])+abs(pc[0]))/2/area*EV_PS_A2_TO_GW_M2
        lp,_=fit_line(z[left]-zi,meanT[left]);rp,_=fit_line(z[right]-zi,meanT[right])
        row=dict(case=name,L_nominal_nm=float(name.split('_L')[1].replace('nm','')),
            L_box_nm=(g['zhi_A']-g['zlo_A'])/10,Lx_nm=g['lx_A']/10,Ly_nm=g['ly_A']/10,
            area_nm2=area/100,n_blocks=len(blocks),block_ps=50,
            R_mean_m2K_GW=r.mean(),R_SD_m2K_GW=r.std(ddof=1),R_SEM_m2K_GW=r.std(ddof=1)/np.sqrt(len(r)),
            J_mean_GW_m2=j.mean(),J_SD_GW_m2=j.std(ddof=1),delta_T_mean_K=dt.mean(),delta_T_SD_K=dt.std(ddof=1),
            R_from_full_profile_m2K_GW=(lp[1]-rp[1])/jfull,J_full_GW_m2=jfull,
            hot_cold_imbalance_full_pct=200*abs(abs(ph[0])-abs(pc[0]))/(abs(ph[0])+abs(pc[0])),
            interface_z_nm=zi/10,SiC_fit_start_nm=z[left].min()/10,SiC_fit_end_nm=z[left].max()/10,
            diamond_fit_start_nm=z[right].min()/10,diamond_fit_end_nm=z[right].max()/10,
            SiC_fit_bins=int(left.sum()),diamond_fit_bins=int(right.sum()))
        summary.append(row)
        for excluded in (5.,7.5,10.,12.5,15.):
            try: ml,mr=masks(z,g,excluded)
            except ValueError: continue
            rs=[]
            for arr,b in zip(Ts,blocks):
                p,_=fit_line(z[ml]-zi,arr[ml]);q,_=fit_line(z[mr]-zi,arr[mr])
                rs.append((p[1]-q[1])/b['J_mean_GW_m2'])
            sensitivity.append(dict(case=name,interface_exclusion_A=excluded,bath_buffer_A=5,
                R_mean_m2K_GW=np.mean(rs),R_SD_m2K_GW=np.std(rs,ddof=1),
                SiC_fit_bins=int(ml.sum()),diamond_fit_bins=int(mr.sum())))
        cases[name]=dict(summary=row,blocks=blocks,z=z,zi=zi,g=g,T=Ts,Tmean=meanT,Tsd=sdT,
                         left=left,right=right,es=es,qh=qh,qc=qc,lp=lp,rp=rp)
    for fn,rows in [('Si_size_summary.csv',summary),('Si_size_block_statistics.csv',all_blocks),
                    ('Si_temperature_profiles.csv',profile_rows),('Si_heat_exchange.csv',energy_rows),
                    ('Si_fit_window_sensitivity.csv',sensitivity)]:
        write_csv(out/fn,rows)
    (out/'Si_size_summary.json').write_text(json.dumps(summary,indent=2))
    return cases

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path(__file__).resolve().parent/'raw_inputs')
    parser.add_argument('--output',type=Path,default=Path('size_recalculated'))
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    result=analyze(args.input,args.output)
    for case in ORDER:
        s=result[case]['summary']
        print(case, 'mean %.6f, block SD %.6f'%(s['R_mean_m2K_GW'],s['R_SD_m2K_GW']))
