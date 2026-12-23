"""Recalculate the fixed-end spectral summaries in Figs. 11 and 12 from the deposited columns."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
FOLDER = HERE / 'fixed'
TABLES = HERE.parent / 'transport'
SIDES = ['SiC', 'Diamond']
KEY = ['T_K', 'gap_A']
VALUES = ['PPR_SiC', 'PPR_Diamond', 'S_total', 'S_z']


def check(got, expected, keys, values):
    left = got.set_index(keys).sort_index()
    right = expected.set_index(keys).sort_index()
    assert left.index.is_unique and right.index.is_unique and left.index.equals(right.index)
    np.testing.assert_allclose(left[values].values, right[values].values, rtol=0, atol=1e-10, equal_nan=True)


def one_record(record):
    raw = pd.read_csv(FOLDER / record.file)
    f = raw.frequency_THz.values
    np.testing.assert_allclose(f, np.arange(1001) / 5.0, atol=1e-11)
    row = dict(T_K=record.T_K, gap_A=record.gap_A, seed=record.seed)
    curves = {}
    for side in SIDES:
        p = raw[side + '_total_PDOS_per_THz'].values
        q = raw[side + '_total_mass_weighted_spectral_PPR'].values
        keep = p > 1.0e-4 * p.max()
        assert np.isfinite(q[keep]).all()
        w = np.where(keep, p, 0.)
        row['PPR_' + side] = trapezoid(np.where(keep, q * p, 0.), f) / trapezoid(w, f)
        curves[side] = np.where(keep, q, np.nan)[:251]
    for direction, name in (('total', 'S_total'), ('out_of_plane', 'S_z')):
        pair = [raw[side + '_' + direction + '_PDOS_per_THz'].values for side in SIDES]
        row[name] = trapezoid(np.minimum(*pair), f)
    return row, curves


def main():
    records = pd.read_csv(FOLDER / 'index.csv')
    assert len(records) == 120
    all_rows, samples = [], {}
    for r in records.itertuples():
        row, curves = one_record(r)
        all_rows.append(row)
        for side, q in curves.items():
            samples.setdefault((r.T_K, r.gap_A, side), []).append(q)
    seeds = pd.DataFrame(all_rows)
    check(seeds, pd.read_csv(TABLES / 'ppr_by_seed.csv'), KEY + ['seed'], VALUES)
    cond = pd.read_csv(TABLES / 'conditions.csv')
    check(seeds.groupby(KEY, as_index=False)[VALUES].mean(), cond, KEY, VALUES)
    print("Verified 120 seed records and 40 condition means for Fig. 11.")
    cols = ['R', 'Pzz', 'S_total', 'S_z', 'PPR_SiC', 'PPR_Diamond']
    means = cond.groupby('T_K', as_index=False)[cols].mean()
    check(means, pd.read_csv(TABLES / 'temperature_means.csv'), ['T_K'], cols)
    centered = cond[cols] - cond.groupby('T_K')[cols].transform('mean')
    corr = pd.read_csv(TABLES / 'correlations.csv', index_col=0)
    for data, name in [(cond[cols], 'pooled'), (centered, 'within_T')]:
        np.testing.assert_allclose(data.corr()['R'].loc[cols], corr.loc[cols, name], rtol=0, atol=1e-10)
    print('Verified pooled and temperature-centered Pearson correlations.')
    stored = pd.read_csv(TABLES / 'ppr_curves.csv')
    assert len(stored) == 20080
    axis = np.arange(251) / 5.0
    means = {k: np.mean(q,axis=0) for k,q in samples.items()}
    delta = {}
    for (T, gap, side), ppr in means.items():
        group = stored[(stored.T_K == T) & (stored.gap_A == gap) & (stored.side == side)].sort_values('frequency_THz')
        change = ppr - means[T, 0.8, side]
        delta[T, gap, side] = change
        for a,b in [(axis,group.frequency_THz), (ppr,group.PPR_mean), (change,group.delta_PPR)]:
            np.testing.assert_allclose(a,b,rtol=0,atol=1e-10,equal_nan=True)
    bands = pd.read_csv(TABLES / 'ppr_band_differences.csv')
    assert len(bands)==350
    for b in bands.itertuples():
        arr = delta[b.T_K,b.gap_A,b.side]
        v = arr[(axis >= b.low_THz) & (axis < b.high_THz) & np.isfinite(arr)]
        assert len(v) == b.n
        np.testing.assert_allclose([v.mean(),v.min(),v.max()],[b.mean_delta,b.min,b.max],rtol=0,atol=1e-10)
    print('Verified 20,080 frequency rows and 350 band summaries for Fig. 12.')


if __name__ == '__main__':
    main()
