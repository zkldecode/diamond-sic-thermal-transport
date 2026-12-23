#!/usr/bin/env python3
"""Si-terminated diamond/SiC static binding energies; stdlib-only calculation driver."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from convert_dft_structures import read_extxyz, write_lammps_data, norm, cross

ROOT = Path(__file__).resolve().parent
CONVERSION = 16.02176634  # eV/A^2 -> J/m^2
POTENTIALS = {
    'T': 'SiC_from_upload.tersoff',
    'D': 'C_Tersoff_sp3_Shi2021.tersoff',
    'S': 'SiC_Vashishta_2007.vashishta',
}

def save_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def energy_block(tag, slab, potential):
    delete = ''
    if slab == 'D':
        delete = 'group remove type 2 3\ndelete_atoms group remove\n'
    elif slab == 'S':
        delete = 'group remove type 1\ndelete_atoms group remove\n'
    style = 'vashishta' if potential == 'S' else 'tersoff'
    mapping = 'C C C' if potential == 'D' else 'C C Si'
    return f'''clear
units metal
dimension 3
boundary p p p
atom_style atomic
atom_modify map array
newton on
read_data model.data
{delete}pair_style {style}
pair_coeff * * "potentials/{POTENTIALS[potential]}" {mapping}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
thermo 1
thermo_style custom step atoms pe
thermo_modify norm no
run 0
print "ENERGY {tag} $(pe:%.16g)"
'''

def check_inputs(frames, dft_path, min_gap, max_gap):
    if any(a['config_role'] == 'interface' and a['termination'] != 'Siterm' for a in frames):
        raise ValueError('This package accepts Si-terminated structures only.')
    refs = {a['reference_type']: a for a in frames if a['config_role'] == 'reference'}
    if set(refs) != {'diamond', 'SiC_Si_terminated'}:
        raise ValueError('Need exactly the original diamond and Si-terminated SiC references.')
    selected = sorted([a for a in frames if a['config_role'] == 'interface'
                       and min_gap <= a['gap_A'] <= max_gap], key=lambda a: a['gap_A'])
    if not selected:
        raise ValueError('No selected interface structures.')
    with dft_path.open() as f:
        dft = {round(float(r['gap_A']), 8): float(r['binding_energy_J_m2'])
               for r in csv.DictReader(f) if r['termination'] == 'Si-terminated'}
    Eref = sum(a['dft_total_energy_eV'] for a in refs.values())
    for a in selected:
        if len(a['species']) != 196:
            raise ValueError('Expected original 196-atom interface.')
        for ref in refs.values():
            if any(abs(x-y) > 1e-8 for v,w in zip(a['cell'],ref['cell']) for x,y in zip(v,w)):
                raise ValueError('Reference and interface cells differ.')
        area = norm(cross(a['cell'][0], a['cell'][1]))
        target = (a['dft_total_energy_eV']-Eref)/area*CONVERSION
        csv_target = dft.get(round(a['gap_A'], 8))
        if csv_target is None or abs(target-csv_target) > 1e-6:
            raise ValueError(f"DFT reference mismatch at gap={a['gap_A']}")
        a['area_A2'], a['binding_DFT'] = area, target
    return selected, refs

def evaluate(frame, folder, blocks, command, potential_dir, prepare_only):
    folder.mkdir(parents=True, exist_ok=True)
    local_pot = folder/'potentials'
    if not local_pot.exists():
        local_pot.mkdir()
    for filename in POTENTIALS.values():
        shutil.copy2(potential_dir/filename, local_pot/filename)
    _, counts = write_lammps_data(frame, folder/'model.data', 100, 'top')
    expected = {1:100,2:48,3:48} if frame['config_role']=='interface' else (
        {1:100,2:0,3:0} if frame['reference_type']=='diamond' else {1:0,2:48,3:48})
    if counts != expected:
        raise ValueError(f'Incorrect layer assignment: {counts}')
    (folder/'in.lammps').write_text('\n'.join(energy_block(*b) for b in blocks), encoding='utf-8')
    if prepare_only:
        return None
    env = dict(os.environ)
    env.setdefault('OMP_NUM_THREADS','1')
    with (folder/'stdout.log').open('w') as log:
        p = subprocess.run(command+['-in','in.lammps','-log','log.lammps'],
                           cwd=folder,stdout=log,stderr=subprocess.STDOUT,env=env)
    text = (folder/'stdout.log').read_text(errors='replace')
    values = {m[0]:float(m[1]) for m in re.findall(r'^ENERGY\s+(\w+)\s+([-+\d.eE]+)\s*$',text,re.M)}
    if p.returncode or any(tag not in values for tag,_,_ in blocks):
        raise RuntimeError(f'LAMMPS failed (exit={p.returncode}); inspect {folder}/stdout.log')
    if not all(math.isfinite(x) for x in values.values()):
        raise ValueError(f'Nonfinite energy in {folder}')
    return values

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--xyz',type=Path,default=ROOT/'structures_Siterm.xyz')
    p.add_argument('--dft',type=Path,default=ROOT/'dft_reference_Siterm.csv')
    p.add_argument('--potentials',type=Path,default=ROOT/'potentials')
    p.add_argument('--output',type=Path,default=ROOT/'results')
    p.add_argument('--min-gap',type=float,default=1.0)
    p.add_argument('--max-gap',type=float,default=3.0)
    p.add_argument('--lammps',default=os.environ.get('LAMMPS_CMD','lmp_mpi'),
                   help='Executable or quoted MPI command, e.g. "mpirun -np 64 lmp_mpi"')
    p.add_argument('--prepare-only',action='store_true',help='Validate DFT and write inputs without running LAMMPS')
    p.add_argument('--no-plot',action='store_true')
    args = p.parse_args()
    if not all(math.isfinite(x) for x in [args.min_gap,args.max_gap]) or not 0 <= args.min_gap <= args.max_gap:
        p.error('Require finite 0 <= min-gap <= max-gap')
    args.xyz=args.xyz.resolve();args.dft=args.dft.resolve();args.potentials=args.potentials.resolve()
    for filename in POTENTIALS.values():
        if not (args.potentials/filename).is_file():
            p.error(f'Missing potential: {filename}')
    command=shlex.split(args.lammps)
    if not command:
        p.error('--lammps cannot be empty')
    if not args.prepare_only and not shutil.which(command[0]):
        p.error(f'Executable not found: {command[0]}')
    out=args.output.resolve()
    if (out/'calculation_metadata.json').exists() or (out/'binding_results_tersoff.csv').exists():
        p.error(f'Output already has results: {out}. Select a new --output directory.')
    out.mkdir(parents=True,exist_ok=True)
    selected,refs=check_inputs(read_extxyz(args.xyz),args.dft,args.min_gap,args.max_gap)
    manifest=[dict(termination='Si-terminated',gap_A=a['gap_A'],n_atoms=len(a['species']),
                   source_frame=a['source_frame'],area_A2=a['area_A2'],
                   E_bind_DFT_J_m2=a['binding_DFT']) for a in selected]
    save_csv(out/'selected_structures.csv',manifest)
    metadata=dict(termination='Si-terminated',n_points=len(selected),min_gap_A=args.min_gap,
                  max_gap_A=args.max_gap,units='metal',boundary='p p p',relaxation=False,n_interfaces=1,
                  definition='[E_D_sp3(D)+E_S_Vashishta(S)+E_T(D+S)-E_T(D)-E_T(S)-E_D_sp3(D_ref)-E_S_Vashishta(S_ref)]/A',
                  interface_coupling='E_T(D+S)-E_T(D)-E_T(S); fragments retain interface coordinates',
                  lammps_command=command,prepare_only=args.prepare_only,
                  hashes={str(q.name):hashlib.sha256(q.read_bytes()).hexdigest()
                          for q in [args.xyz,args.dft]+[args.potentials/v for v in POTENTIALS.values()]})
    (out/'calculation_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    ED=evaluate(refs['diamond'],out/'lammps_jobs'/'reference_diamond',
                [('D_ref','all','D'),('TD_ref','all','T')],command,args.potentials,args.prepare_only)
    ES=evaluate(refs['SiC_Si_terminated'],out/'lammps_jobs'/'reference_SiC_Siterm',
                [('S_ref','all','S'),('TS_ref','all','T')],command,args.potentials,args.prepare_only)
    if not args.prepare_only:
        save_csv(out/'reference_energies.csv',[
            dict(reference='diamond',E_original_bulk_eV=ED['D_ref'],E_Tersoff_eV=ED['TD_ref']),
            dict(reference='SiC_Si_terminated',E_original_bulk_eV=ES['S_ref'],E_Tersoff_eV=ES['TS_ref'])])
    rows=[]
    for i,a in enumerate(selected):
        folder=out/'lammps_jobs'/f"{i:03d}_Siterm_d{a['gap_A']:.4f}"
        en=evaluate(a,folder,[('Tfull','all','T'),('TD','D','T'),('TS','S','T'),
                              ('D','D','D'),('S','S','S')],command,args.potentials,args.prepare_only)
        if args.prepare_only:
            continue
        coupling=en['Tfull']-en['TD']-en['TS']
        internal=en['D']+en['S']
        reference=ED['D_ref']+ES['S_ref']
        total=internal+coupling
        binding=total-reference
        A=a['area_A2']; eb=binding/A*CONVERSION; dft=a['binding_DFT']
        unified=(en['Tfull']-ED['TD_ref']-ES['TS_ref'])/A*CONVERSION
        rows.append(dict(termination='Si-terminated',gap_A=a['gap_A'],area_A2=A,
                         E_T_full_eV=en['Tfull'],E_T_diamond_fragment_eV=en['TD'],
                         E_T_SiC_fragment_eV=en['TS'],E_coupling_Tersoff_eV=coupling,
                         E_diamond_sp3_eV=en['D'],E_SiC_Vashishta_eV=en['S'],
                         E_mixed_total_eV=total,E_original_reference_eV=reference,
                         E_bulk_deformation_eV=internal-reference,
                         E_bind_mixed_eV=binding,E_bind_Tersoff_interface_J_m2=eb,
                         E_coupling_Tersoff_J_m2=coupling/A*CONVERSION,
                         E_bind_unified_Tersoff_J_m2=unified,
                         work_of_adhesion_J_m2=-eb,E_bind_DFT_J_m2=dft,error_J_m2=eb-dft))
        save_csv(out/'binding_results_tersoff.csv',rows)
        print(f"{i+1}/{len(selected)}  d={a['gap_A']:.2f} A  Tersoff-interface={eb:.6f}  DFT={dft:.6f} J/m2",flush=True)
    if args.prepare_only:
        print(f'Prepared {len(selected)} Si-terminated cases and 2 reference cases in {out}')
        return
    best=min(rows,key=lambda r:r['E_bind_Tersoff_interface_J_m2'])
    dbest=min(rows,key=lambda r:r['E_bind_DFT_J_m2'])
    summary=dict(n_points=len(rows),Tersoff_sampled_min_gap_A=best['gap_A'],
                 Tersoff_sampled_min_J_m2=best['E_bind_Tersoff_interface_J_m2'],
                 DFT_sampled_min_gap_A=dbest['gap_A'],DFT_sampled_min_J_m2=dbest['E_bind_DFT_J_m2'],
                 RMSE_J_m2=math.sqrt(sum(r['error_J_m2']**2 for r in rows)/len(rows)),
                 MAE_J_m2=sum(abs(r['error_J_m2']) for r in rows)/len(rows),
                 max_abs_bulk_deformation_eV=max(abs(r['E_bulk_deformation_eV']) for r in rows),
                 max_abs_mixed_minus_unified_J_m2=max(abs(r['E_bind_Tersoff_interface_J_m2']-r['E_bind_unified_Tersoff_J_m2']) for r in rows),
                 minimum_at_scan_boundary=best['gap_A'] in [rows[0]['gap_A'],rows[-1]['gap_A']])
    save_csv(out/'summary.csv',[summary])
    if not args.no_plot:
        try:
            from plot_binding_tersoff import plot
            plot(out/'binding_results_tersoff.csv',out)
        except ImportError:
            print('Calculation finished. Install matplotlib and run plot_binding_tersoff.py to draw figures.',file=sys.stderr)
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()
