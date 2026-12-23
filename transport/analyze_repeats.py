from pathlib import Path
import json, hashlib, argparse
import numpy as np
from analysis_core import geo, profiles, thermo, fit, csvwrite

OUT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--inputs',type=Path,default=OUT.parent/'fixed_repeats')
args=parser.parse_args()
old=json.loads((OUT/'seed1_and_freez_metrics.json').read_text())
rows=[dict(r,seed=1,source='original figure metrics; analysis_core.py') for r in old if r['dataset']!='free_z']
audits=[]; blocks_out=[]; profile_out=[]
for seed in [2,3]:
 cases=sorted((args.inputs/f'seed{seed}'/'results'/'cases').glob(f'*/*/seed{seed}'))
 assert len(cases)==40
 for case in cases:
  label='fixed_'+case.parent.parent.name[3:]; T=int(case.parent.name[1:-1])
  cfg=json.loads((case/'settings.json').read_text()); g=geo(case/'geometry.dat')
  e=np.loadtxt(case/'Ener_equ.dat'); p=profiles(case/'temp_equ.dat')
  assert len(p)==5 and p[-1][0]==1000000 and e[0,1]==0 and e[-1,1]==250
  assert all(p[i][0]==600000+100000*i for i in range(5))
  assert np.isfinite(e).all() and all(np.isfinite(a).all() for _,a in p)
  assert np.all(np.diff(e[:,1])>0)
  hot=e[:,2]-e[0,2]; cold=-(e[:,3]-e[0,3]); time=e[:,1]
  assert 'Q_hot_to_atoms_eV' in (case/'Ener_equ.dat').read_text().splitlines()[0]
  ch,rh=fit(time,hot); cc,rc=fit(time,cold)
  assert ch[0]>0 and cc[0]>0
  def transport(exclude=10,margin=5,last=5,record=False):
   jumps=[]; rr=[]
   for step,a in p[-last:]:
    z=g['zlo_A']+a[:,1]*(g['zhi_A']-g['zlo_A'])
    zi=e[(e[:,0]>step-100000)&(e[:,0]<=step),7].mean()
    lo=(a[:,2]>0)&(z>=g['BL2_A']+margin)&(z<=zi-exclude)
    hi=(a[:,2]>0)&(z>=zi+exclude)&(z<=g['BR1_A']-margin)
    assert lo.sum()>=3 and hi.sum()>=3
    cl=np.polyfit(z[lo]-zi,a[lo,3],1); cr=np.polyfit(z[hi]-zi,a[hi,3],1)
    jump=cl[1]-cr[1]; assert jump>0
    end=(step-500000)*.0005; m=(time>=end-50)&(time<=end)
    bh,_=fit(time[m],hot[m]);bc,_=fit(time[m],cold[m])
    jb=(bh[0]+bc[0])/2*16021.76634/g['area_A2']
    jumps.append(jump); rr.append(jump/jb)
    if record:
     blocks_out.append(dict(dataset=label,T_K=T,seed=seed,end_ps=end,R_m2K_GW=rr[-1]))
     for i in range(len(z)):
      predicted=np.polyval(cl if lo[i] else cr,z[i]-zi) if lo[i] or hi[i] else float('nan')
      profile_out.append(dict(dataset=label,T_K=T,seed=seed,end_ps=end,z_A=z[i],T_K_bin=a[i,3],count=a[i,2],fit_side='SiC' if lo[i] else 'diamond' if hi[i] else 'excluded',residual_K=a[i,3]-predicted))
   m=time>=(5-last)*50; h,_=fit(time[m],hot[m]);c,_=fit(time[m],cold[m])
   flux=(h[0]+c[0])/2*16021.76634/g['area_A2']
   return np.mean(jumps)/flux, np.std(rr,ddof=1), np.mean(jumps),flux
  R,sd,jump,flux=transport(record=True)
  windows=[transport(x,y)[0] for x in [7.5,10,15] for y in [5,10]]
  pt=[(h,a) for h,a in thermo(case/'log.nemd') if 'Pzz' in h and len(a)>=100]
  assert len(pt)==2
  h,a=pt[1]; selected=a[(a[:,h.index('Step')]>=550000)&(a[:,h.index('Step')]<=600000)]
  assert len(selected)==51
  pressure=selected[:,h.index('Pzz')].mean()/10000
  log=(case/'log.nemd').read_text()
  completed=(case/'COMPLETED').exists() and any(line.startswith('Si-terminated') and line.endswith('sampling finished.') for line in log.splitlines())
  assert completed and not any(line.startswith('ERROR:') for line in log.splitlines())
  audit=dict(dataset=label,T_K=T,seed=seed,completed=completed,velocity_seed=cfg['velocity_seed'],
   hot_seed=cfg['hot_seed'],cold_seed=cfg['cold_seed'],settings=cfg,
   errors={f.name:f.read_text(errors='replace') for f in case.glob('*.err')},
   hashes={n:hashlib.sha256((case/n).read_bytes()).hexdigest() for n in ['20nm.morse.data','potential_Siterm.inc','potentials/best_dispersion.table','potentials/C_Tersoff_sp3_Shi2021.tersoff','potentials/SiC_Vashishta_2007.vashishta']})
  audits.append(audit)
  rows.append(dict(dataset=label,T_K=T,seed=seed,R_m2K_GW=R,R_block_SD=sd,deltaT_K=jump,J_GW_m2=flux,
   area_A2=g['area_A2'],hot_power_eV_ps=ch[0],cold_power_eV_ps=cc[0],power_imbalance_percent=abs(ch[0]-cc[0])/((ch[0]+cc[0])/2)*100,
   hot_R2=rh,cold_R2=rc,R_last150ps=transport(last=3)[0],R_window_min=min(windows),R_window_max=max(windows),
   NVT_Pzz_GPa=pressure,native_R_m2K_GW=json.loads((case/'itr_result.json').read_text())['ITR_m2K_per_GW'],source=str(case)))
assert len(rows)==120
assert len({a[k] for a in audits for k in ['velocity_seed','hot_seed','cold_seed']})==240
for label in {r['dataset'] for r in rows}:
 for T in [250,300,350,400,450]:
  aa=[a for a in audits if a['dataset']==label and a['T_K']==T]
  assert aa[0]['hashes']==aa[1]['hashes']
summary=[]
for label in sorted({r['dataset'] for r in rows}):
 for T in [250,300,350,400,450]:
  rs=sorted([r for r in rows if r['dataset']==label and r['T_K']==T],key=lambda r:r['seed'])
  v=np.array([r['R_m2K_GW'] for r in rs]); pv=np.array([r['NVT_Pzz_GPa'] for r in rs])
  free=next(r for r in old if r['dataset']=='free_z' and r['T_K']==T)
  summary.append(dict(dataset=label,T_K=T,n=3,seed1=v[0],seed2=v[1],seed3=v[2],R_m2K_GW=v.mean(),R_seed_SD=v.std(ddof=1),
   CV_percent=100*v.std(ddof=1)/v.mean(),NVT_Pzz_GPa=pv.mean(),Pzz_seed_SD=pv.std(ddof=1),
   relative_to_freez_percent=100*(v.mean()/free['R_m2K_GW']-1),R_block_SD=None))
metrics=summary+[r for r in old if r['dataset']=='free_z']
csvwrite(OUT/'individual_fixed_results.csv',rows); csvwrite(OUT/'fixed_mean_SD.csv',summary)
csvwrite(OUT/'new_seed_time_blocks.csv',blocks_out);csvwrite(OUT/'temperature_fit_residuals.csv',profile_out)
(OUT/'audit.json').write_text(json.dumps(audits,indent=2))
(OUT/'metrics.json').write_text(json.dumps(metrics,indent=2))
print(json.dumps(summary,indent=2))
print('NEW MAX IMBALANCE',max(r['power_imbalance_percent'] for r in rows if r['seed']>1))
print('ALL MAX TIME TAIL DIFFERENCE',max(abs(r['R_last150ps']/r['R_m2K_GW']-1)*100 for r in rows))
