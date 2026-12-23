"""Re-score the archived Si-terminated model and refit its Morse-only control."""
from pathlib import Path
import sys
import itertools
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import differential_evolution, minimize
from optimize_morse import CurvePoint, load_dft_curves, score_termination
ROOT = Path(__file__).resolve().parent
STATIC = ROOT.parent / 'static'
sys.path.insert(0, str(STATIC))
from siterm_core import load_frames, EV_A2_TO_J_M2

def pair_distances(frame, cutoff):
    cell = frame['cell']
    inv = np.linalg.inv(cell)
    pos = frame['pos']
    delta = pos[frame['types'] == 1, None, :] - pos[frame['types'] == 3][None, :, :]
    frac = delta @ inv
    width = cutoff * np.linalg.norm(inv, axis=0)
    bounds = zip(np.ceil(frac.min(axis=(0, 1)) - width).astype(int),
                 np.floor(frac.max(axis=(0, 1)) + width).astype(int))
    result = []
    for offset in itertools.product(*(range(lo, hi+1) for lo, hi in bounds)):
        rad = np.linalg.norm(delta - np.array(offset) @ cell, axis=2)
        result.extend(rad[rad < cutoff])
    return np.asarray(result)

def main():
    all_frames = load_frames(STATIC / 'input/dft_structures.xyz')
    frames = sorted((fr for fr in all_frames if fr['termination']=='Siterm' and fr['config_role']=='interface' and 1 <= fr['gap_A'] <= 3),key=lambda v:v['gap_A'])
    gaps = np.array([fr['gap_A'] for fr in frames])
    dft_points = load_dft_curves(ROOT/'dft_all_results_with_dft3.csv')['Siterm']
    dft = np.array([p.energy for p in dft_points if 1 <= p.gap <= 3])
    assert len(gaps)==len(dft)==22
    published = pd.read_csv(ROOT/'reference_fit_energies.csv').set_index('gap_A').loc[gaps,'E_bind_J_m2'].to_numpy()
    lam = pd.read_csv(STATIC/'results/data/lambda_at_dft_gaps.csv').query('lambda_value == 1').set_index('gap_A').loc[gaps]
    assert np.max(np.abs(lam.E_bind_J_m2-published)) < 1e-7
    # Cubic interpolation accelerates repeated evaluation of precisely the same pair sum.
    # Two independent starting populations are followed by bounded local refinement.
    cutoff = 12.
    scales = EV_A2_TO_J_M2 / np.array([fr['area_A2'] for fr in frames])
    distances = [pair_distances(fr,cutoff) for fr in frames]
    alpha_grid = np.linspace(2.4,3.4,201)
    def sums(r, m):
        return np.array([np.exp(-m*a*r).sum() for a in alpha_grid])
    tab1 = CubicSpline(alpha_grid, np.stack([sums(r,1) for r in distances],axis=1))
    tab2 = CubicSpline(alpha_grid, np.stack([sums(r,2) for r in distances],axis=1))
    counts = np.array([len(r) for r in distances])
    def energy(params, direct=False):
        depth, alpha, r0 = params
        lo = np.exp(alpha*r0)
        end = np.exp(-alpha*(cutoff-r0))
        s1 = np.array([np.exp(-alpha*r).sum() for r in distances]) if direct else tab1(alpha)
        s2 = np.array([np.exp(-2*alpha*r).sum() for r in distances]) if direct else tab2(alpha)
        return scales * depth*(lo*lo*s2-2*lo*s1-counts*(end*end-2*end))
    def score(values):
        return score_termination(dft_points,[CurvePoint(x,y) for x,y in zip(gaps,values)],'Siterm')
    bounds=[(.45,1.10),(2.4,3.4),(1.7,1.85)]
    best=None
    for seed in [1741,3977]:
        opt=differential_evolution(lambda v:score(energy(v)).score,bounds,seed=seed,tol=1e-9,popsize=11,maxiter=160,polish=False)
        local=minimize(lambda v:score(energy(v)).score,opt.x,method='Nelder-Mead',bounds=bounds,options={'maxiter':1200,'xatol':1e-12,'fatol':1e-12})
        if best is None or local.fun<best.fun:best=local
    control=energy(best.x,True)
    assert np.max(abs(control-energy(best.x)))<1e-6
    assert abs(score(published).score-.0467264)<1e-6
    assert np.max(np.abs(energy([.7413292501,2.7640854287,1.73327173], True)-lam.E_CSi_Morse_eV*scales))<3e-6
    tercsv = pd.read_csv(STATIC/'tersoff_comparison.csv').set_index('gap_A').loc[gaps]
    ter = tercsv.E_bind_Tersoff_interface_J_m2.to_numpy()
    assert np.max(abs(tercsv.E_bind_DFT_J_m2-dft)) < 2e-7
    curves = pd.DataFrame({'gap_A':gaps,'DFT':dft,'Morse_C6':published,'Morse_only':control,'Tersoff':ter})
    curves.to_csv(ROOT/'model_curves_J_m2.csv',index=False)
    rows=[]
    for name, val in [('DFT',dft),('Morse_C6',published),('Morse_only',control),('Tersoff',ter)]:
        res=score(val); diff=(val-dft)
        rows.append(dict(model=name,objective=res.score,equilibrium_A=res.metrics['model_equilibrium_gap_A'],well_J_m2=res.metrics['model_well_depth_J_m2'],RMSE_1p10_to_3_J_m2=np.sqrt(np.mean(diff[gaps>=1.1]**2)),RMSE_2p00_to_3_J_m2=np.sqrt(np.mean(diff[gaps>=2]**2)),weighted_energy_RMSE_J_m2=res.metrics['energy_rmse_J_m2'],weighted_traction_RMSE_GPa=res.metrics['force_rmse_GPa']))
    summary=pd.DataFrame(rows)
    summary.to_csv(ROOT/'fit_metrics.csv',index=False)
    pd.DataFrame([best.x],columns=['D0_eV','alpha_per_A','r0_A']).to_csv(ROOT/'morse_only_refit.csv',index=False)
    print(summary.to_string(index=False)); print('Morse-only parameters',best.x)
if __name__=='__main__':
    main()
