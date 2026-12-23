"""Read-only startup inventory; never imports the MPI-enabled LAMMPS library."""
import argparse
import importlib.util
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


def command(args):
    print('CHECK:', ' '.join(args), flush=True)
    try:
        result = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=15)
        print(result.stdout, flush=True)
        return result
    except (OSError, subprocess.TimeoutExpired) as error:
        print(type(error).__name__ + ': ' + str(error), flush=True)
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--lmp', required=True)
    args = parser.parse_args()
    print('Python:', sys.executable, sys.version, flush=True)
    for key in ['SLURM_JOB_ID','SLURM_NTASKS','SLURM_PROCID','SHC_MPI_TYPE',
                'I_MPI_PMI_LIBRARY','I_MPI_ROOT','CONDA_PREFIX']:
        print(key + '=' + os.environ.get(key, '<unset>'), flush=True)
    libraries = []
    spec = importlib.util.find_spec('lammps')
    print('LAMMPS module specification:', spec.origin if spec else '<not found>', flush=True)
    if spec and spec.submodule_search_locations:
        for folder in spec.submodule_search_locations:
            libraries.extend(Path(folder).glob('liblammps*.so*'))
    for library in sorted(set(libraries)):
        print('LAMMPS library candidate:', library.resolve(), flush=True)
    if shutil.which('ldd'):
        for binary in [Path(args.lmp), *sorted(set(libraries))]:
            command(['ldd', str(binary)])
    if os.environ.get('SLURM_JOB_ID') and shutil.which('srun'):
        result = command(['srun','--mpi=list'])
        if result is not None and result.returncode == 0:
            selected = os.environ.get('SHC_MPI_TYPE','pmi2')
            available = set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', result.stdout))
            if selected not in available:
                raise RuntimeError(f'Selected MPI type {selected} is absent from srun --mpi=list')


if __name__ == '__main__':
    main()
