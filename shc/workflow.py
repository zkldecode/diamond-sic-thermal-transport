#!/usr/bin/env python3
"""Non-MPI driver; run each LAMMPS worker in an explicit job step."""
import argparse
import faulthandler
import json
import os
from pathlib import Path
import shlex
import sys
import traceback
from datetime import datetime, timezone
from process_runner import run_stage, stamp

ROOT = Path(__file__).resolve().parent


def progress(message):
    print(f'[{stamp()}] {message}', flush=True)


def open_library():
    progress('Import lammps Python module')
    import lammps as module
    progress('LAMMPS module: ' + str(module.__file__))
    progress('Create LAMMPS instance / initialize MPI')
    lmp = module.lammps(cmdargs=['-log','none','-screen','none'])
    progress('LAMMPS initialized; version=' + str(lmp.version()))
    progress('LAMMPS library: ' + str(getattr(lmp.lib, '_name', 'unknown')))
    size = lmp.extract_setting('world_size')
    if size is not None and size > 1:
        lmp.close()
        raise RuntimeError(f'This Python worker requires one MPI process; got {size}')
    return lmp


def close_library(lmp):
    lmp.close()
    progress('Finalize LAMMPS/MPI')
    # All replay engines must be closed before this end-of-worker operation.
    if hasattr(lmp, 'finalize'): lmp.finalize()
    progress('LAMMPS/MPI finalized')


def preflight(case):
    for name in ['numpy','scipy','matplotlib']:
        progress('Import ' + name)
        module = __import__(name)
        progress(name + ' OK: ' + str(getattr(module, '__version__', 'unknown')))
    lmp = open_library()
    try:
        for style in ['tersoff','vashishta','morse','table','hybrid/overlay','zero']:
            if not lmp.has_style('pair', style):
                raise RuntimeError('LAMMPS Python library lacks pair style ' + style)
        progress('Read model and select cross-interface atoms')
        from baseline_model import read_atomic_data
        from shc_core import CrossForces
        import numpy as np
        model = read_atomic_data(case/'20nm.morse.data')
        atoms = model['atoms']
        sic_top = max(a['z'] for a in atoms if a['type'] != 1)
        dia_bottom = min(a['z'] for a in atoms if a['type'] == 1)
        subset = [a for a in atoms if dia_bottom-16 < a['z'] < sic_top+16]
        subset.sort(key=lambda a:a['id'])
        box = np.array([model['bounds'][x] for x in 'xyz'])
        xyz = np.array([[float(v) for v in a['fields'][2:5]] for a in subset])
        progress(f'Build cross-interface potential: {len(subset)} atoms')
        engine = CrossForces(case, box, [a['id'] for a in subset], [a['type'] for a in subset], xyz)
        try:
            progress('Evaluate one cross-interface force snapshot')
            engine.evaluate(xyz, box)
        finally: engine.close()
        info = dict(python_lammps_version=lmp.version(), gzip_dump=lmp.has_style('dump','custom/gz'),
                    python=sys.executable, lammps_library=str(getattr(lmp.lib,'_name','unknown')))
    finally: close_library(lmp)
    (case/'preflight_info.json').write_text(json.dumps(info, indent=2)+'\n')
    progress('PREFLIGHT PASSED')


def analyze_worker(case):
    metadata = json.loads((case/'run_metadata.json').read_text())
    progress('Import spectral-analysis dependencies')
    from shc_core import analyze
    # Keep a handle solely to finalize MPI after analyze() closes its replay engine.
    lmp = open_library()
    try:
        summary = case/'summary.json'
        if summary.exists():
            suffix = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
            summary.rename(case/f'summary_before_post_{suffix}.json')
        progress('Begin trajectory replay and spectral analysis')
        result = analyze(case, case/metadata['dump_file'])
        print(json.dumps(result, indent=2), flush=True)
    finally: close_library(lmp)
    progress('ANALYSIS COMPLETE')


def single_launcher(explicit=None):
    if explicit is not None: return shlex.split(explicit)
    if os.environ.get('SLURM_JOB_ID'):
        return ['srun', '--mpi='+os.environ.get('SHC_MPI_TYPE','pmi2'),
                '--nodes=1','--ntasks=1','--ntasks-per-node=1','--cpus-per-task=1','--kill-on-bad-exit=1']
    return []


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', type=Path)
    p.add_argument('--lmp', default=os.environ.get('LMP_BIN','lmp_mpi'))
    p.add_argument('--launcher', default='')
    p.add_argument('--serial-launcher', default=None)
    p.add_argument('--post-only', action='store_true')
    p.add_argument('--preflight', action='store_true', help='Run only the Python worker (diagnostics)')
    p.add_argument('--check-only', action='store_true', help='Both bounded startup checks, without MD')
    p.add_argument('--worker', choices=['preflight','post'])
    args = p.parse_args()
    case = args.case.resolve()
    progress('Python started: ' + sys.executable)
    if args.worker or args.preflight:
        faulthandler.enable()
        faulthandler.dump_traceback_later(60, repeat=True)
        try:
            if args.worker == 'post':
                faulthandler.cancel_dump_traceback_later()
                analyze_worker(case)
            else: preflight(case)
        finally: faulthandler.cancel_dump_traceback_later()
        return
    cfg = json.loads((case/'case.json').read_text())
    prefix = single_launcher(args.serial_launcher)
    startup_timeout = float(os.environ.get('SHC_STARTUP_TIMEOUT','300'))
    heartbeat = float(os.environ.get('SHC_HEARTBEAT_SECONDS','30'))
    if startup_timeout <= 0 or heartbeat <= 0:
        raise ValueError('Startup timeout and heartbeat must be positive')
    if not args.post_only:
        if not args.check_only and any((case/x).exists() for x in
                ['log.nemd','screen.nemd','data.final','trajectory.dump','trajectory.dump.gz']):
            raise FileExistsError('MD output already exists. Use --post-only, or a fresh case directory.')
        run_stage('runtime_inventory', [sys.executable,'-u',str(ROOT/'inspect_runtime.py'),'--lmp',args.lmp],
                  case, 'runtime_inventory.log', 90, heartbeat)
        help_log = run_stage('lammps_help', prefix+[args.lmp,'-h'], case, 'lammps_help.log', startup_timeout, heartbeat)
        helptext = help_log.read_text()
        for style in ['tersoff','vashishta','morse','table']:
            if style not in helptext.split(): raise RuntimeError('LAMMPS executable lacks ' + style)
        run_stage('python_preflight', prefix+[sys.executable,'-u',str(ROOT/'workflow.py'),str(case),'--worker','preflight'],
                  case, 'preflight.log', startup_timeout, heartbeat)
        info = json.loads((case/'preflight_info.json').read_text())
        if args.check_only:
            progress('STARTUP CHECK PASSED; no MD was run')
            return
        compressed = cfg['prefer_gzip_dump'] and 'custom/gz' in helptext.split()
        dump_file = 'trajectory.dump.gz' if compressed else 'trajectory.dump'
        style = 'custom/gz' if compressed else 'custom'
        (case/'run_metadata.json').write_text(json.dumps(dict(info, dump_file=dump_file, dump_style=style,
            lammps_executable=args.lmp, launcher=args.launcher, python=sys.executable), indent=2)+'\n')
        command = shlex.split(args.launcher)+[args.lmp,'-in','in.lammps','-log','log.nemd',
                  '-var','dump_style',style,'-var','dump_file',dump_file,'-var','shc_every',str(cfg['sample_every'])]
        run_stage('nemd', command, case, 'screen.nemd', heartbeat=heartbeat)
    if not (case/'log.nemd').exists() or 'SHC_SAMPLING_COMPLETE' not in (case/'log.nemd').read_text():
        raise RuntimeError('Cannot analyze an incomplete MD run')
    run_stage('spectral_analysis', prefix+[sys.executable,'-u',str(ROOT/'workflow.py'),str(case),'--worker','post'],
              case, 'postprocess.log', heartbeat=heartbeat)
    progress('CASE COMPLETE')


if __name__ == '__main__':
    try: main()
    except Exception as error:
        traceback.print_exc()
        print(f'STOP: {type(error).__name__}: {error}', file=sys.stderr, flush=True)
        sys.exit(1)
