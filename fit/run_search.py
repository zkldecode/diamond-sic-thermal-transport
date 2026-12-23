"""Re-run the original four-parameter Si-terminated search with local LAMMPS."""
from pathlib import Path
import argparse
import shlex
import subprocess
import sys

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,help='New output directory')
    parser.add_argument('--lammps',default='lmp',help='LAMMPS executable or MPI launch command')
    args=parser.parse_args()
    here=Path(__file__).resolve().parent
    result=args.output.resolve()
    result.mkdir(parents=True,exist_ok=False)
    shared=result/'structures'
    subprocess.run([sys.executable,str(here/'convert_dft_structures.py'),str(here.parent/'static/input/dft_structures.xyz'),'-o',str(shared),'--n-diamond-c','100','--diamond-side','top'],check=True)
    cmd=shlex.join([sys.executable,str(here/'run_batch_morse.py'),'--manifest',str(shared/'manifest.csv'),'--params','{params}','--input-script','{input_script}','--targets','{termination}','--lammps',args.lammps,'--max-gap','3.0','--output','{run_dir}/binding_results_morse.csv'])
    subprocess.run([sys.executable,str(here/'optimize_morse.py'),'optimize','--initial-params',str(here/'initial_parameters.json'),'--dft-csv',str(here/'dft_all_results_with_dft3.csv'),'--lammps-input-template',str(here/'in.binding_single.morse.lammps'),'--runner-cmd',cmd,'--runner-cwd',str(here),'--result-glob','binding_results_morse.csv','--output-dir',str(result/'search'),'--targets','Siterm','--profile','thermal','--max-evals','504','--population-size','24','--seed','20260902','--optimize-rdamp','--bounds-json',str(here/'bounds_used.json')],check=True)
if __name__=='__main__':
    main()
