"""Table 2 inputs and post-processing. This utility never starts a simulation."""
from pathlib import Path
import argparse
import csv
import json
import math
import shutil
import statistics as stats
import sys

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT.parent
sys.path.insert(0, str(ROOT / 'scripts'))
from analyze import analyze, collect

SETTINGS = json.loads((ROOT / 'inputs/settings.json').read_text())['jobs']
FIELDS = ['R_m2K_GW', 'gap_NEMD_tail_A', 'traction_NEMD_tail_GPa']


def read_csv(name):
    with (ARCHIVE / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def verify():
    rows = read_csv('seed_results.csv')
    assert len(rows) == len(SETTINGS) == 18
    grouped = {}
    for cfg, row in zip(SETTINGS, rows):
        job = cfg['job']
        assert all(row[k] == str(v) for k,v in job.items())
        assert row['status'] == 'ok'
        case, model, n = job['case'], job['model'], job['replicate']
        folder = ROOT / 'inputs' / case
        assert (folder / 'model.data').is_file() and (folder / 'groups.inc').is_file()
        inc = (folder / f'seed{n}.inc').read_text()
        for key in ['velocity_seed','hot_seed','cold_seed']:
            assert f"variable {key} equal {job[key]}" in inc.splitlines()
        assert math.isclose(float(row['deltaT_K']) / float(row['J_GW_m2']), float(row['R_m2K_GW']), rel_tol=1e-10)
        grouped.setdefault((case,model), {})[n] = row
    data = read_csv('summary_by_model.csv')
    assert len(grouped) == len(data) == 6
    for row in data:
        group = grouped[row['case'],row['model']]
        assert set(group) == {1,2,3}
        for field in FIELDS:
            values = [float(r[field]) for r in group.values()]
            for method, name in [(stats.mean,'mean'),(stats.stdev,'seed_SD')]:
                assert math.isclose(method(values), float(row[field+'_'+name]), rel_tol=1e-9, abs_tol=1e-10)
    for case in ('free', 'fixed0p8', 'fixed3p6'):
        ratios = []
        for model in ('morse','tersoff'):
            group = grouped[case,model]
            ratios.append(stats.mean(float(row['R_m2K_GW']) for row in group.values()))
        print(f'{case}: Morse + C6 = {ratios[0]:.5f}, Tersoff = {ratios[1]:.5f}, difference = {100*(ratios[1]/ratios[0]-1):+.2f}%')
    print('Verified all 18 assignments, seedwise resistance values and six sets of means and sample SDs.')


def location(base, j):
    return base / j['model'] / j['case'] / ('seed' + str(j['replicate']))


def prepare(base):
    base.mkdir(parents=True, exist_ok=False)
    for cfg in SETTINGS:
        job = cfg['job']
        folder = location(base, job)
        folder.mkdir(parents=True)
        sources = {'in.nemd':'in.nemd', 'monitor.inc':'monitor.inc',
                   job['case'] + '/model.data':'model.data', job['case'] + '/groups.inc':'groups.inc',
                   job['case'] + '/seed' + str(job['replicate']) + '.inc':'run.inc',
                   job['model'] + '.inc':'interaction.inc'}
        for name, to in sources.items():
            shutil.copyfile(ROOT / 'inputs' / name, folder / to)
        shutil.copytree(ROOT / 'potentials', folder / 'potentials')
        (folder / 'settings.json').write_text(json.dumps(cfg, indent=2) + '\n')
    print('Prepared 18 self-contained LAMMPS cases in', base)


def analyze_runs(base):
    for cfg in SETTINGS:
        job = cfg['job']
        folder = location(base, job)
        if not (folder / 'completed.txt').is_file():
            raise SystemExit(f'Incomplete LAMMPS output in {folder}')
        if json.loads((folder/'settings.json').read_text()) != cfg:
            raise SystemExit(f'Inconsistent metadata in {folder}')
    for cfg in SETTINGS:
        folder = location(base, cfg['job'])
        results = analyze(folder, cfg['job'], cfg['protocol'])
        (folder / 'result.json').write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')
    collect(base, [c['job'] for c in SETTINGS])
    print('Calculated seedwise values, grouped estimates and paired differences in', base)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='mode', required=True)
    sub.add_parser('verify')
    for name in ('prepare','analyze'):
        sub.add_parser(name).add_argument('directory',type=Path)
    args = parser.parse_args()
    if args.mode == 'verify':
        verify()
    elif args.mode == 'prepare':
        prepare(args.directory.resolve())
    else:
        analyze_runs(args.directory.resolve())
