# Fixed-end size series at 300 K (Fig. 5)

The length series uses nominal lengths of 10, 20, 30 and 40 nm at the reference lateral size. The area series uses 20 nm cells with five lateral sizes. The 20 nm reference cell is common to both series. There are eight trajectories. Each uses fixed end atoms, a 350 K bath on the SiC side, a 250 K bath on the diamond side, and the same initial velocity seed (1231). The input records for each case specify the end constraint, lateral area and fitting coordinates.

## Reproducing the tables

From the root of Supplementary Data S1 run `python size/analyze_si_size.py --output size_recalculated` with Python 3 and NumPy. It reads the eight folders under [raw_inputs/](raw_inputs/). This is a post-processing calculation. The archived input excerpts document the original runs, including the immobilized end regions. The geometry, profiles and energy records suffice to reconstruct the tables. The source configuration paths in the original LAMMPS inputs refer to the simulation runs and are not needed for this calculation.

- [Si_size_summary.csv](Si_size_summary.csv) lists dimensions, areas, the mean and sample standard deviation (SD) of the five block resistances and fit-window information. The separate estimate from the full trajectory is provided for comparison.
- [Si_size_block_statistics.csv](Si_size_block_statistics.csv) gives 40 block-level temperature jumps, fluxes and resistances. The figures use the mean of five ratios of jump to flux per geometry.
- [Si_temperature_profiles.csv](Si_temperature_profiles.csv) contains temperatures, per-bin means, sample SDs, coordinates relative to the interface and indicators of the regression windows. The profile plots omit the immobilized end layers.
- [Si_heat_exchange.csv](Si_heat_exchange.csv) contains cumulative heat exchange from the start of production divided by the measured area. Positive values indicate energy entering the cell.
- [Si_fit_window_sensitivity.csv](Si_fit_window_sensitivity.csv) varies the distance from the interface excluded when fitting the temperature. Both sides must have three or more retained bins.

## Statistical interpretation

The 250 ps production window contains five consecutive 50 ps blocks. Separate linear fits in the two materials exclude bin centers within 10 Å of the interface and 5 Å of the thermostat edges. Their extrapolated temperature difference at the same interface plane gives the jump. For each block, the mean magnitude of the two energy slopes divided by the area gives the heat flux.

In Fig. 5, the resistance bars and temperature shading show one full sample SD (divisor 4) across five blocks of a single trajectory. The blocks can be correlated. These SDs quantify temporal variability only. The 20 nm, 1 × 1 cell gives 0.890 ± 0.066 m² K GW⁻¹. Figure 6(a) uses a separate released-end temperature series and reports variation between three velocity seeds. Table 2 uses another set of matched simulations.
