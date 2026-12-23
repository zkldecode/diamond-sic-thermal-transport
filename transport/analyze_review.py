"""Calculate side-specific band weights, PPR across seeds, and pointwise resistance intervals."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.integrate import trapezoid
root=Path(__file__).resolve().parent
spectra=root.parent/'spectra'
rows=[]
for T in [250,300,350,400,450]:
    ds=[pd.read_csv(spectra/'inputs'/f'seed{s}'/f'{T}K_spectra.csv') for s in [1,2,3]]
    f=ds[0].frequency_THz.to_numpy()
    assert all(np.array_equal(f, d.frequency_THz) for d in ds)
    for side in ['SiC','Diamond']:
        p=np.array([d[f'{side}_total_PDOS_per_THz'] for d in ds])
        pr=np.array([d[f'{side}_total_spectral_PR'] for d in ds])
        good=((p>p.max(axis=1)[:,None]*1.e-4)&np.isfinite(pr)).all(axis=0)
        assert np.allclose(trapezoid(p, f, axis=1), 1)
        for j in range(3):
            one={'T_K':T,'seed':j+1,'side':side,'ppr_at_20_THz':pr[j,np.isclose(f,20)][0]}
            band=good & (f>=18)&(f<=25)
            one['ppr_bandmean_18_25']=pr[j,band].mean()
            one['valid_bins_18_25']=int(band.sum())
            for lo,hi in [(18,25),(20,25),(25,32),(30,45),(35,45)]:
                m=(f>=lo)&(f<=hi)
                one[f'weight_{lo}_{hi}']=trapezoid(p[j,m],f[m])
            m=(f>=25)&(f<=32)
            one['peak_25_32_per_THz']=p[j,m].max()
            one['area_over_peak_25_32_THz']=one['weight_25_32']/one['peak_25_32_per_THz']
            one['peak_position_25_32_THz']=f[m][np.argmax(p[j,m])]
            one['overlap_0_200']=trapezoid(ds[j].total_overlap_per_THz,f)
            rows.append(one)
seed_stats=pd.DataFrame(rows)
seed_stats.to_csv(root/'band_statistics_by_seed.csv',index=False)
stats=seed_stats.drop(columns=['seed']).groupby(['T_K','side']).agg(['mean','std'])
stats.columns=['_'.join(v) for v in stats.columns]
stats.reset_index().to_csv(root/'band_statistics.csv',index=False)
plots=pd.read_csv(root/'plot_data.csv')
out=[]
# The three runs in each condition are independent. One original random stream is
# reused across configurations. A Bonferroni interval for the difference allows
# arbitrary dependence between the two group means.
q=t.ppf(1-0.05/4,2)
for _,fix in plots[plots.dataset.str.startswith('fixed')].iterrows():
    free=plots[(plots.dataset=='free_z')&(plots.T_K==fix.T_K)].iloc[0]
    delta=fix.R_m2K_GW-free.R_m2K_GW
    half=q*(fix.R_seed_SD+free.R_seed_SD)/np.sqrt(3)
    out.append(dict(T_K=fix.T_K,gap_A=fix.initial_gap_label_A,R_fixed=fix.R_m2K_GW,SD_fixed=fix.R_seed_SD,R_free=free.R_m2K_GW,SD_free=free.R_seed_SD,delta_R=delta,lower95_delta=delta-half,upper95_delta=delta+half,relative_mean_percent=100*delta/free.R_m2K_GW))
out=pd.DataFrame(out).sort_values(['T_K','gap_A'])
out.to_csv(root/'resistance_contrasts.csv',index=False)
assert len(out)==40
print(stats.loc[(slice(None),'SiC'),['ppr_at_20_THz_mean','ppr_at_20_THz_std','ppr_bandmean_18_25_mean','ppr_bandmean_18_25_std','valid_bins_18_25_mean','weight_20_25_mean','weight_25_32_mean','peak_25_32_per_THz_mean','peak_position_25_32_THz_mean','weight_30_45_mean','weight_35_45_mean','overlap_0_200_mean']].round(5).to_string())
print(stats.loc[(slice(None),'Diamond'),['weight_30_45_mean','weight_35_45_mean','ppr_at_20_THz_mean']].round(5).to_string())
print('excludes zero',((out.lower95_delta>0)|(out.upper95_delta<0)).sum(),'crit',q)
print(out[(out.T_K==450)&(out.gap_A.isin([.8,2.4]))].round(5).to_string(index=False))
