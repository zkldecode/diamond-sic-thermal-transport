# Fixed-end spectra for Figs. 11 and 12

The [index](index.csv) maps five nominal temperatures, eight initial separations and three velocity seeds to the 120 spectra. Each CSV contains seven columns copied at the original precision from the archived 1.0 nm selection on each side. The data comprise frequency in THz, the normalized total and out-of-plane PDOS in THz⁻¹, and the dimensionless total mass-weighted spectral participation ratio for each material. Other component spectra, alternate window widths and raw velocity histories are outside this extract.

The spectra use a 20 ps time series sampled every 0.0025 ps, seven overlapping 5 ps Hann windows with 50% overlap, and 0.2 THz bins from 0 to 200 THz. For the 300 K, 2.0 Å, replicate 1 case, the archived spectrum was recovered from the saved trajectory using the original atom selection and the type-based masses of 12.0107 u for carbon and 28.0855 u for silicon. Its source is marked in the index.

## Calculations

1. For each trajectory, integrate the pointwise minimum of the two normalized PDOS curves over 0–200 THz. Do this separately for the total and out-of-plane spectra.
2. For each material and replicate, retain frequencies where the total PDOS exceeds 10⁻⁴ of its peak. Set the weights to zero outside this mask. Divide the trapezoidal integral of PDOS times PPR by that of the retained PDOS on the original frequency grid. These values are recorded in [ppr_by_seed.csv](../../transport/ppr_by_seed.csv). The means over the three seeds appear in [conditions.csv](../../transport/conditions.csv).
3. For the displayed 0–50 THz range in Fig. 12, average the mass-weighted PPR over three seeds at each frequency and subtract the mean at the same temperature and 0.8 Å. The [frequency table](../../transport/ppr_curves.csv) contains 20,080 rows. The [350 band summaries](../../transport/ppr_band_differences.csv) include the lower endpoint and exclude the upper endpoint.
4. Compute pooled Pearson correlations from the 40 condition means. For the within-temperature values, subtract the mean across the eight gaps at each temperature from each variable before calculating its correlation with resistance. See [temperature means](../../transport/temperature_means.csv) and [correlations](../../transport/correlations.csv).

Run `python spectra/verify_fixed.py` from the root of Supplementary Data S1 to compare the calculated values with the stored tables.
