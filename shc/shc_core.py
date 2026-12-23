#!/usr/bin/env python3
"""Exact cross-potential force/velocity cospectrum for the supplied hybrid model.

The full MD uses the original bulk and interface potentials. A serial LAMMPS
instance evaluates only cross-material forces on saved NEMD snapshots; it does
not integrate, minimize, thermostat, or change the recorded trajectory.
"""
import ctypes
import gzip
import json
import shlex
from pathlib import Path
import numpy as np
from scipy.fft import rfft, rfftfreq

EV_PER_PS_TO_W = 1.602176634e-7
EV_A2_PS_TO_GW_M2 = 16021.76634

def dumps(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as stream:
        while True:
            line=stream.readline()
            if not line:return
            if line.strip()!='ITEM: TIMESTEP':raise ValueError('Invalid dump header: '+line)
            step=int(stream.readline())
            if stream.readline().strip()!='ITEM: NUMBER OF ATOMS':raise ValueError('Missing atom count')
            n=int(stream.readline())
            line=stream.readline()
            if not line.startswith('ITEM: BOX BOUNDS') or any(x in line.split() for x in ('xy','xz','yz','abc')):
                raise ValueError('Only native text dumps with orthogonal boxes are supported')
            box=np.array([[float(x) for x in stream.readline().split()] for _ in range(3)])
            if box.shape!=(3,2):raise ValueError('Invalid orthogonal bounds')
            fields=stream.readline().split()[2:]
            rows=[stream.readline() for _ in range(n)]
            if any(not row for row in rows):raise ValueError('Truncated trajectory')
            data=np.fromstring(' '.join(rows),sep=' ')
            if data.size!=n*len(fields):raise ValueError('Malformed atom records')
            data=data.reshape(n,len(fields))
            cols={k:data[:,i] for i,k in enumerate(fields)}
            ids=cols['id'].astype(np.int64)
            order=np.argsort(ids)
            if np.unique(ids).size!=n:raise ValueError('Duplicate atom IDs')
            yield step,box,{key:val[order] for key,val in cols.items()}

class CrossForces:
    """Use LAMMPS itself so table interpolation and periodic images are exact."""
    def __init__(self, case, box, ids, types, xyz):
        from lammps import lammps
        self.case=Path(case);self.box=np.array(box);self.n=len(ids)
        self.ids=np.array(ids,dtype=np.int64);self.types=np.array(types,dtype=int)
        self.engine=lammps(cmdargs=['-log','none','-screen','none'])
        lines=['Cross-interface snapshot; serial local IDs preserve sorted trajectory order',
               '',f'{self.n} atoms','3 atom types','']
        for d,(lo,hi) in zip('xyz',box):lines.append(f'{lo:.17g} {hi:.17g} {d}lo {d}hi')
        lines += ['','Masses','','1 12.0107','2 12.0107','3 28.0855','','Atoms # atomic','']
        for i,(typ,r) in enumerate(zip(types,xyz),1):
            lines.append(f'{i} {int(typ)} '+' '.join(f'{x:.17g}' for x in r))
        snapshot=self.case/'cross_snapshot.data'
        snapshot.write_text('\n'.join(lines)+'\n')
        for cmd in ['units metal','atom_style atomic','atom_modify map array sort 0 0.0',
                    'boundary p p f',f'read_data "{snapshot}" nocoeff']:
            self.engine.command(cmd)
        # Paths inside the original include are made absolute, with no coefficient changes.
        for line in (self.case/'potential_cross.inc').read_text().splitlines():
            line=line.split('#',1)[0].strip()
            if line:
                tokens=shlex.split(line)
                tokens=[('"'+str(self.case/token)+'"') if token.startswith('potentials/') else token
                        for token in tokens]
                line=' '.join(tokens)
                self.engine.command(line)
        for cmd in ['neighbor 2.0 bin','neigh_modify every 1 delay 0 check no one 10000',
                    'thermo 1000000000','thermo_style custom step pe','thermo_modify norm no lost error']:
            self.engine.command(cmd)

    def evaluate(self,xyz,box):
        if not np.allclose(box[:2],self.box[:2],rtol=0,atol=1e-9):
            raise ValueError('Lateral cell changed during NEMD; this fixed-area analysis must be revised.')
        arr=np.array(xyz,dtype=np.float64,order='C',copy=True)
        # Snapshot dumps may contain periodic coordinates just outside the box.
        for axis in (0,1):
            lo,hi=self.box[axis];arr[:,axis]=lo+(arr[:,axis]-lo)%(hi-lo)
        if np.any(arr[:,2]<=self.box[2,0]) or np.any(arr[:,2]>=self.box[2,1]):
            raise ValueError('Captured atoms left the replay z envelope')
        self.engine.scatter_atoms('x',1,3,arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        self.engine.command('run 0 pre yes post no')
        ptr=self.engine.gather_atoms('f',1,3)
        force=np.ctypeslib.as_array(ptr,shape=(3*self.n,)).reshape(self.n,3).copy()
        if not np.all(np.isfinite(force)):raise ValueError('Non-finite replay force')
        return force

    def close(self):self.engine.close()

def cospectrum(forces,velocities,types,dt_ps):
    """One-sided density per THz, eV/(ps THz); SiC -> diamond positive.

    P = 1/2 [sum_D F_D.v_D - sum_S F_S.v_S]. Each force includes only
    cross interactions. The direction split retains the entire force component.
    No mean removal, absolute value, or negative-frequency-bin clipping is used.
    """
    n=len(forces)
    if n<4:raise ValueError('At least four samples per FFT block are required')
    weights=np.hanning(n)
    norm=np.sum(weights**2)
    signs=np.where(np.asarray(types)==1,0.5,-0.5)
    spectrum=np.zeros((n//2+1,3))
    # Small atom batches limit FFT memory without changing the estimator.
    for first in range(0,len(types),128):
        sl=slice(first,first+128)
        ff=rfft(forces[:,sl,:]*weights[:,None,None],axis=0)
        vv=rfft(velocities[:,sl,:]*weights[:,None,None],axis=0)
        spectrum += np.sum((ff.conj()*vv).real*signs[sl][None,:,None],axis=1)
    factors=np.full(n//2+1,2.0)
    factors[0]=1.0
    if n%2==0:factors[-1]=1.0
    spectrum *= (dt_ps/norm)*factors[:,None]
    freq=rfftfreq(n,d=dt_ps)  # 1/ps = THz
    instantaneous=np.sum(forces*velocities*signs[None,:,None],axis=(1,2))
    window_mean=np.sum(instantaneous*weights**2)/norm
    integral=spectrum.sum()*(freq[1]-freq[0])
    if not np.isclose(integral,window_mean,rtol=1e-10,atol=1e-10):
        raise ArithmeticError('Cospectrum Parseval check failed')
    return freq,spectrum,float(np.mean(instantaneous)),float(window_mean)

def load_profiles(path):
    blocks=[];steps=[]
    with open(path) as f:
        while True:
            line=f.readline()
            if not line:break
            if not line.strip() or line.startswith('#'):continue
            header=line.split()
            if len(header)!=3:raise ValueError('Invalid ave/chunk block header')
            step,n=int(header[0]),int(header[1])
            rows=np.array([[float(x) for x in f.readline().split()] for _ in range(n)])
            if rows.shape!=(n,4):raise ValueError('Expected chunk, z, count, T columns')
            steps.append(step);blocks.append(rows)
    if not blocks:raise ValueError('No temperature-profile blocks')
    if any(x.shape!=blocks[0].shape or not np.allclose(x[:,:2],blocks[0][:,:2]) for x in blocks):
        raise ValueError('Temperature bin coordinates changed')
    return np.array(steps),np.array(blocks)

def thermal_summary(case,cfg):
    case=Path(case)
    state=np.loadtxt(case/'state.dat',comments='#',ndmin=2)
    energy=np.loadtxt(case/'bath_energy.dat',comments='#',ndmin=2)
    if len(state)<3 or len(energy)<3:raise ValueError('Too few thermo samples')
    area=np.mean(state[:,2])
    if np.ptp(state[:,2])>1e-8*area:raise ValueError('Area not constant during sampling')
    center=np.mean((state[:,3]+state[:,4])/2)
    gap=np.mean(state[:,4]-state[:,3])
    hot_edge=np.max(state[:,10]);cold_edge=np.min(state[:,11])
    if np.min(state[:,12])<=0:raise ValueError('Incomplete cross-interface capture detected')
    steps,profiles=load_profiles(case/'temperature_profile.dat')
    z=profiles[0,:,1]
    count=profiles[:,:,2]
    denom=count.sum(axis=0)
    temp=np.divide((profiles[:,:,3]*count).sum(axis=0),denom,out=np.full_like(z,np.nan),where=denom>0)
    masks=[(z>hot_edge+cfg['fit_exclude_bath_A'])&(z<center-cfg['fit_exclude_interface_A']),
           (z>center+cfg['fit_exclude_interface_A'])&(z<cold_edge-cfg['fit_exclude_bath_A'])]
    fits=[];r2s=[]
    for mask in masks:
        mask &= np.isfinite(temp)&np.all(count>0,axis=0)
        if mask.sum()<4:raise ValueError('Too few populated bulk temperature bins for fit')
        co=np.polyfit(z[mask],temp[mask],1);pred=np.polyval(co,z[mask])
        sst=np.sum((temp[mask]-temp[mask].mean())**2)
        fits.append(co);r2s.append(float(1-np.sum((temp[mask]-pred)**2)/sst) if sst>0 else None)
    delta=float(np.polyval(fits[0],center)-np.polyval(fits[1],center))
    if delta<=0:raise ValueError('Non-positive interface temperature jump: inspect profile')
    slopes=[np.polyfit(energy[:,1],energy[:,i],1)[0] for i in (2,3)]
    if slopes[0]*slopes[1]>=0:raise ValueError('Hot and cold bath slopes must have opposite signs')
    power=float((abs(slopes[0])+abs(slopes[1]))/2)
    g=power*EV_A2_PS_TO_GW_M2/area/delta
    summary=dict(case_name=cfg['case_name'],temperature_K=cfg['temperature_K'],
                 boundary_mode=cfg['boundary_mode'],initial_gap_A=cfg['initial_gap_A'],
                 velocity_seed=cfg['velocity_seed'],seed_count=1,
                 area_A2=float(area),interface_z_A=float(center),mean_plane_gap_A=float(gap),
                 delta_T_interface_K=delta,bath_slope_hot_eV_ps=float(slopes[0]),
                 bath_slope_cold_eV_ps=float(slopes[1]),bath_power_eV_ps=power,
                 bath_imbalance_fraction=float(abs(abs(slopes[0])-abs(slopes[1]))/power),
                 G_bath_GW_m2_K=float(g),R_bath_m2_K_GW=float(1/g),
                 traction_GPa=float(np.mean(state[:,8])),pzz_GPa=float(np.mean(state[:,9])*1e-4),
                 profile_R2=r2s,profile_fit_coefficients=[x.tolist() for x in fits],
                 minimum_capture_margin_A=float(np.min(state[:,12])))
    np.savetxt(case/'temperature_fit.csv',np.c_[z,count.mean(axis=0),temp,
               np.polyval(fits[0],z),np.polyval(fits[1],z),masks[0],masks[1]],delimiter=',',
               header='z_A,mean_count,T_K,fit_SiC_K,fit_Diamond_K,used_SiC,used_Diamond',comments='')
    # The exact SHC window is fixed by the first trajectory snapshot.
    return summary,state,steps,profiles

def analyze(case,trajectory):
    case=Path(case).resolve();cfg=json.loads((case/'case.json').read_text())
    summary,state,profile_steps,profiles=thermal_summary(case,cfg)
    frames=dumps(trajectory)
    first_step,box,first=next(frames)
    ids=first['id'].astype(np.int64);types=first['type'].astype(int)
    xyz=np.column_stack([first[x] for x in ('x','y','z')])
    if not set(types).issubset({1,2,3}) or not np.any(types==1) or not np.any(types!=1):
        raise ValueError('Invalid material types in SHC capture')
    # Enlarge only replay z, which is nonperiodic and does not affect any force.
    replay_box=box.copy();replay_box[2,0]-=20;replay_box[2,1]+=20
    engine=CrossForces(case,replay_box,ids,types,xyz)
    block_n=cfg['fft_block_samples'];n=len(ids)
    fbuf=np.empty((block_n,n,3));vbuf=np.empty_like(fbuf)
    spectra=[];powers=[];window_powers=[];block_ends=[];force_checks=[]
    expected=cfg['sampling_steps']//cfg['sample_every'];count=0;fill=0;previous=first_step
    sample_dt=cfg['dt_ps']*cfg['sample_every']
    state_lookup={int(row[0]):row for row in state}
    try:
        for step,framebox,frame in frames:
            if step-previous!=cfg['sample_every']:raise ValueError('Missing/nonuniform trajectory samples')
            previous=step
            if not np.array_equal(frame['id'],ids) or not np.array_equal(frame['type'],types):
                raise ValueError('Atom ID/type membership changed')
            pos=np.column_stack([frame[x] for x in ('x','y','z')])
            vel=np.column_stack([frame[x] for x in ('vx','vy','vz')])
            force=engine.evaluate(pos,framebox)
            if step in state_lookup:
                reference=state_lookup[step][5:8];actual=force[types==1].sum(axis=0)
                diff=np.max(np.abs(actual-reference))
                allowed=cfg['force_absolute_tolerance_eV_A']+cfg['force_relative_tolerance']*np.max(np.abs(reference))
                force_checks.append([step,*reference,*actual,diff,allowed])
                if diff>allowed:
                    raise ValueError(f'Cross-force mismatch at step {step}: {diff:g} > {allowed:g} eV/A. Check capture/potential.')
            fbuf[fill]=force;vbuf[fill]=vel;fill+=1;count+=1
            if fill==block_n:
                freq,spec,power,wp=cospectrum(fbuf,vbuf,types,sample_dt)
                spectra.append(spec);powers.append(power);window_powers.append(wp);block_ends.append(step)
                fill=0
                print(f"{cfg['case_name']}: block {len(spectra)}, {count}/{expected} frames",flush=True)
                # Reproducible partial spectral checkpoint, without loading all trajectories.
                np.savez(case/'spectral_checkpoint.npz',frequency_THz=freq,
                         power_density_blocks=np.array(spectra),block_ends=np.array(block_ends))
    finally:engine.close()
    if count!=expected or fill:
        raise ValueError(f'Incomplete trajectory: {count} frames, expected {expected}; partial block={fill}')
    if not force_checks:raise ValueError('No timestamps shared by force diagnostics and trajectory')
    if profile_steps[-1]!=previous or profile_steps[0]-first_step!=cfg['profile_frequency']:
        raise ValueError('Profile and spectral sampling windows disagree')
    spec=np.array(spectra);df=freq[1]-freq[0]
    flux_blocks=spec*EV_A2_PS_TO_GW_M2/summary['area_A2']
    flux_xyz=flux_blocks.mean(axis=0)
    flux=flux_xyz.sum(axis=1)
    flux_sd=flux_blocks.sum(axis=2).std(axis=0,ddof=1) if len(spec)>1 else np.full_like(freq,np.nan)
    np.savetxt(case/'spectral_heat_current.csv',
               np.c_[freq,spec.mean(axis=0).sum(axis=1)*EV_PER_PS_TO_W,
                     flux,flux_sd,flux_xyz[:,2],flux_xyz[:,0]+flux_xyz[:,1],np.cumsum(flux)*df],
               delimiter=',',comments='',
               header='frequency_THz,power_W_THz,flux_GW_m2_THz,flux_time_block_SD,flux_z,flux_xy,cumulative_flux_GW_m2')
    conv=EV_A2_PS_TO_GW_M2/summary['area_A2']/summary['delta_T_interface_K']
    gblocks=spec*conv
    gxyz=gblocks.mean(axis=0);g=gxyz.sum(axis=1)
    sd=gblocks.sum(axis=2).std(axis=0,ddof=1) if len(spec)>1 else np.full_like(g,np.nan)
    cumulative=np.cumsum(g)*df
    out=np.c_[freq,g,sd,gxyz[:,2],gxyz[:,0]+gxyz[:,1],cumulative]
    np.savetxt(case/'spectral_conductance.csv',out,delimiter=',',comments='',
               header='frequency_THz,g_total_GW_m2_K_THz,g_time_block_SD,g_z,g_xy,G_cumulative_GW_m2_K')
    np.savez_compressed(case/'spectral_blocks.npz',frequency_THz=freq,g_xyz_blocks=gblocks,
                        block_end_steps=np.array(block_ends),power_eV_ps=np.array(powers),
                        window_weighted_power_eV_ps=np.array(window_powers))
    np.savetxt(case/'force_validation.csv',np.array(force_checks),delimiter=',',comments='',
        header='step,Fref_x,Fref_y,Fref_z,Freplay_x,Freplay_y,Freplay_z,max_abs_error,tolerance_eV_A')
    bands=[]
    for low,high in [(0,15),(15,20),(20,25),(25,30),(30,45),(45,50),(50,float(freq[-1]+df))]:
        mask=(freq>=low)&(freq<high)
        values=gblocks[:,mask,:].sum(axis=(1,2))*df
        bands.append([low,min(high,float(freq[-1])),values.mean(),
                      values.std(ddof=1) if len(values)>1 else np.nan])
    np.savetxt(case/'band_contributions.csv',bands,delimiter=',',comments='',
               header='f_low_THz,f_high_THz,G_GW_m2_K,time_block_SD_GW_m2_K')
    focus=[]
    for low,high in [(15,19),(20,25),(30,45),(36,41)]:
        values=gblocks[:,(freq>=low)&(freq<high),:].sum(axis=(1,2))*df
        focus.append([low,high,values.mean(),values.std(ddof=1) if len(values)>1 else np.nan])
    np.savetxt(case/'focus_band_contributions.csv',focus,delimiter=',',comments='',
               header='f_low_THz,f_high_THz,G_GW_m2_K,time_block_SD_GW_m2_K')
    block_integrals=gblocks.sum(axis=(1,2))*df
    block_indices=np.arange(1,len(spec)+1)
    running_g=np.cumsum(block_integrals)/block_indices
    np.savetxt(case/'sampling_convergence.csv',
               np.c_[block_indices,block_indices*block_n*sample_dt,block_integrals,running_g,
                     np.cumsum(powers)/block_indices,
                     (running_g-summary['G_bath_GW_m2_K'])/summary['G_bath_GW_m2_K']],
               delimiter=',',comments='',
               header='blocks,sampling_ps,block_G_GW_m2_K,cumulative_mean_G_GW_m2_K,cumulative_raw_power_eV_ps,G_vs_full_window_bath_fraction')
    raw_power=float(np.mean(powers));spec_power=float(np.mean(window_powers))
    closure=(raw_power-summary['bath_power_eV_ps'])/summary['bath_power_eV_ps']
    spectral_closure=(float(cumulative[-1])-summary['G_bath_GW_m2_K'])/summary['G_bath_GW_m2_K']
    summary.update(sampling_ps=count*sample_dt,fft_block_ps=block_n*sample_dt,
        fft_block_count=len(spec),sample_dt_ps=sample_dt,frequency_resolution_THz=float(df),
        Nyquist_THz=float(freq[-1]),G_spectral_GW_m2_K=float(cumulative[-1]),
        raw_interface_power_eV_ps=raw_power,window_weighted_interface_power_eV_ps=spec_power,
        raw_power_vs_bath_fraction=closure,spectral_vs_bath_fraction=spectral_closure,
        force_validation_max_error_eV_A=float(np.max(np.array(force_checks)[:,-2])),
        uncertainty_label='Within-trajectory non-overlapping time-block SD; one velocity seed; not seed uncertainty',
        status='REVIEW_CLOSURE' if max(abs(closure),abs(spectral_closure),summary['bath_imbalance_fraction'])>
                    cfg['closure_warning_fraction'] else 'COMPLETE')
    (case/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    return summary
