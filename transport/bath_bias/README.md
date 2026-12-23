# Bath-temperature differences at 250 and 450 K

Sections 2.2 and 3.2 describe this released-end test on the Si-terminated diamond/3C-SiC interface. Figure S1 is the two-panel [PDF](linear_response.pdf) and [PNG](linear_response.png). Panel (a) shows steady-state heat flux against the extrapolated interfacial temperature jump. Panel (b) shows thermal resistance against the imposed bath difference. Points and bars give the mean and sample standard deviation across three velocity seeds.

The six conditions comprise two nominal temperatures and three symmetric hot-minus-cold bath differences. The 25 and 50 K data come from 12 new trajectories. The six 100 K trajectories are the original released-end runs at the two endpoints of the main temperature scan. Each temperature uses three sets of velocity and hot/cold thermostat seeds. Within that temperature, the seed identifiers match across the three bath differences. The original and new runs used different MPI decompositions. The MPI rank counts and seed identifiers are listed in [runs.csv](runs.csv).

## Numerical results

| File | Contents |
| --- | --- |
| [summary_by_bias.csv](summary_by_bias.csv) | Six sets of mean, sample SD and pointwise 95% Student interval for the interfacial jump (K), heat flux (GW m⁻²), resistance (m² K GW⁻¹), interface midpoint and mobile-atom temperature (K). |
| [seed_results.csv](seed_results.csv) | Eighteen seedwise estimates, bath power slopes, sampling windows, fitted-bin counts, fitted and measured temperatures, and diagnostics. |
| [linear_fit_by_seed.csv](linear_fit_by_seed.csv) and [linear_fit.csv](linear_fit.csv) | Free-intercept and through-origin fits for heat flux versus measured interfacial jump, and a prediction at the 100 K bath difference using only the 25 and 50 K values. |
| [paired_bias_effects.csv](paired_bias_effects.csv) | Within-temperature resistance differences between bath settings, paired by seed. Three seedwise differences give the mean, sample SD and 95% Student interval (2 degrees of freedom). The additional marginal interval uses separate 97.5% intervals for the condition means. |
| [endpoint_temperature_effect.csv](endpoint_temperature_effect.csv) | The 450 K minus 250 K resistance difference at each bath setting, and the change in that contrast relative to 100 K bias. Intervals subtract opposite endpoints of the two 97.5% Student intervals for the respective means, allowing for shared seed identifiers across groups. |

## Sampling and interpretation

The imposed bath difference is the difference between thermostat setpoints. The jump in the resistance calculation is the SiC-side temperature minus the diamond-side temperature obtained from separate linear fits extrapolated to the mean interface position. The interface midpoint is the arithmetic mean of those two fitted temperatures. Each spatial bin is averaged by atom count across five 50 ps profiles. Both fits exclude the 10 Å nearest the interface and the 10 Å adjacent to the corresponding bath. The signed cumulative bath energies are sampled every 5 ps. The heat flux is the mean of the power supplied to the atoms by the hot bath and the power removed by the cold bath, divided by the mean cross-sectional area. Each trajectory yields one resistance from the full 250 ps production window.

The free-intercept lines in Fig. S1(a) use the mean slopes and intercepts of the three seedwise fits across the three bath differences. For the independent check on the largest bias, fit a line through the origin to the 25 and 50 K points of each seed. Multiply its slope by the measured interfacial jump at 100 K bath difference, then report 100 × (observed flux − predicted flux) / predicted flux. Percentages for the resistance decrease on heating use the 250 K mean as the denominator at each bath difference. The pointwise intervals describe three-seed sampling uncertainty.

At 450 K with a 25 K bath difference the resistance SD is 0.227 m² K GW⁻¹. The largest imbalance between the two bath power slopes in this condition is 11.2% of their mean. The archived 450 K, 100 K-bias trajectories with seeds 1 and 2 have some mobile atoms beyond the profile grid at the ends. The largest reported monitor values are 73.74 and 91.32 out of 13,324 mobile atoms, respectively. The interior fits in those runs use 12–13 bins on each side. The original estimates and these diagnostics are retained in the tables.

## Recalculating the results

Each directory below `raw/` contains signed bath energies, temperature profiles and the interfacial monitor. New trajectories also include measured hot/cold bath temperatures. [inputs/](inputs/) contains the production method and the run-specific numerical settings for the new cases. The data tables can be regenerated from the outputs with Python 3.8 or later. Matplotlib is needed for the optional plots.

```sh
cd transport/bath_bias
python3 recalculate.py recalculated --plot
```

The two temperatures are nominal thermostat midpoints. The lower-bias runs cover the released-end endpoint temperatures. The intermediate temperatures and fixed-end scan in the manuscript use the 100 K bath difference.
