#!/usr/bin/env python3
"""Generate independent single-seed Free-z and fixed-z initial-gap cases."""
import argparse
import hashlib
import json
import shutil
import contextlib
import io
from pathlib import Path
from baseline_model import read_atomic_data, prepare

ROOT = Path(__file__).resolve().parent

def make_case(name, temperature, gap, mode, cfg, root):
    case = root / 'cases' / name
    if case.exists():
        raise FileExistsError(f'{case} already exists; choose a fresh --root.')
    case.mkdir(parents=True)
    model = read_atomic_data(ROOT / 'assets/input_original.data')
    if any(abs(x) > 1e-12 for x in model['tilt']):
        raise ValueError('This package expects the supplied orthogonal slab.')
    sic_top = max(a['z'] for a in model['atoms'] if a['type'] in (2, 3))
    dia_bottom = min(a['z'] for a in model['atoms'] if a['type'] == 1)
    original_gap = dia_bottom - sic_top
    target_gap = original_gap if gap is None else gap
    delta = target_gap - original_gap
    for atom in model['atoms']:
        if atom['type'] == 1:
            atom['z'] += delta
            atom['fields'][4] = f"{atom['z']:.17g}"
    model['bounds']['z'][1] += delta
    model['velocities'] = []
    settings = json.loads((ROOT / 'assets/settings.json').read_text())
    settings.update(T_equ_K=temperature, T_hot_K=temperature+50, T_cold_K=temperature-50,
                    interface_z_A=sic_top+target_gap/2,
                    production_steps=cfg['sampling_steps'],
                    profile_nevery=cfg['profile_every'],
                    profile_nrepeat=cfg['profile_repeat'],
                    profile_nfreq=cfg['profile_frequency'])
    for key in ['velocity_seed','hot_seed','cold_seed','dt_ps','npt_steps','nvt_steps',
                'nve_check_steps','relax_steps','energy_every']:
        settings[key] = cfg[key]
    with contextlib.redirect_stdout(io.StringIO()):
        prepare(settings, model, case)
    shutil.copytree(ROOT / 'assets/potentials', case / 'potentials')
    for filename in ['potential_Siterm.inc','potential_cross.inc','source_best_parameters.json']:
        shutil.copy2(ROOT / 'assets' / filename, case / filename)
    (case / 'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    metadata = dict(cfg, case_name=name, temperature_K=temperature, boundary_mode=mode,
                    initial_gap_A=target_gap, original_gap_A=original_gap,
                    diamond_rigid_shift_A=delta, seed_label='seed1',
                    source_model_sha256=hashlib.sha256((ROOT/'assets/input_original.data').read_bytes()).hexdigest())
    (case / 'case.json').write_text(json.dumps(metadata,indent=2)+'\n')
    text = (ROOT / 'templates/in.nemd').read_text()
    text = text.replace('@END_FORCE@', '0.0 0.0 NULL' if mode=='free' else '0.0 0.0 0.0')
    text = text.replace('@END_INTEGRATE@', 'fix EndZ Fixed nve' if mode=='free' else '# fixed ends are not integrated')
    for key in ['sample_every','sampling_steps','capture_padding_A']:
        text = text.replace('@'+key+'@',str(cfg[key]))
    (case / 'in.lammps').write_text(text)
    return dict(name=name, temperature_K=temperature, boundary_mode=mode, initial_gap_A=target_gap)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--config',type=Path,default=ROOT/'config.json')
    args=p.parse_args();root=args.root.resolve()
    cfg=json.loads(args.config.read_text())
    for key in ['sample_every','sampling_steps','fft_block_samples','profile_every',
                'profile_repeat','profile_frequency','energy_every']:
        if not isinstance(cfg[key],int) or cfg[key]<=0:raise ValueError(key+' must be a positive integer')
    if cfg['sampling_steps']%cfg['sample_every']:raise ValueError('Sampling steps must be divisible by stride')
    if cfg['sampling_steps']%cfg['profile_frequency']:raise ValueError('Profile blocks must cover sampling run exactly')
    if cfg['profile_every']*cfg['profile_repeat'] != cfg['profile_frequency']:
        raise ValueError('Use contiguous non-overlapping temperature-profile blocks')
    if cfg['sampling_steps']//cfg['sample_every']%cfg['fft_block_samples']:
        raise ValueError('FFT blocks must cover all sampled frames exactly')
    if sum(cfg[k] for k in ['npt_steps','nvt_steps','nve_check_steps','relax_steps'])%cfg['profile_frequency']:
        raise ValueError('The sampling start step must align with profile_frequency')
    if cfg['energy_every']%cfg['sample_every'] or cfg['sampling_steps']%cfg['energy_every']:
        raise ValueError('Thermo diagnostics and trajectory cadence must align')
    specs=[]
    for t in cfg['free_temperatures_K']:
        if not isinstance(t,int) or t<=50:raise ValueError('Free-z temperatures must be integer K > 50')
        specs.append((f'FreeZ_T{t}K_seed1',t,None,'free'))
    for item in cfg['fixed_cases']:
        t=item['temperature_K'];d=item['initial_gap_A']
        if not isinstance(t,int) or t<=50 or not isinstance(d,(int,float)) or d<=0:
            raise ValueError('Invalid fixed-z temperature or gap')
        if abs(d*10-round(d*10))>1e-9:raise ValueError('Case names support gaps to 0.1 A')
        specs.append((f'FixedZ_T{t}K_d{d:.1f}A_seed1'.replace('.','p'),t,d,'fixed'))
    if len({s[0] for s in specs})!=len(specs):raise ValueError('Duplicate case names in config')
    if (root/'manifest.json').exists() or (root/'cases').exists():
        raise FileExistsError(f'{root} already contains cases; do not overwrite computed data.')
    entries=[make_case(*s,cfg,root) for s in specs]
    (root/'manifest.json').write_text(json.dumps(entries,indent=2)+'\n')
    (root/'case_list.txt').write_text(''.join('cases/'+x['name']+'\n' for x in entries))
    print(f'Prepared {len(entries)} single-seed cases in {root}')

if __name__=='__main__':main()
