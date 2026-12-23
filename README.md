# Supplementary Data S1

This repository contains the reference structures, potential parameters, simulation data, and analysis scripts for studying thermal transport across the diamond/3C-SiC interface.

## Files by manuscript figure and table

| Manuscript location | Files | Contents |
| --- | --- | --- |
| Fig. 1 | [Top structures](static/input/dft_structures.xyz), [Bridge structures](registry/Bridge_20_configurations.xyz), [Hollow geometry](registry/Hollow_geometry_only.xyz) | Stacking geometries. The Hollow example at 1.46 Å is the coordinate file for the schematic. The corresponding energy and forces are in the files for Fig. 2. |
| Fig. 2 | [Plotted curves](registry/Fig2_curves.csv), [energies, forces and source frames](registry/Top_Bridge_Hollow_DFT.csv) | Binding energy per unit area and normal traction on diamond for Top, Bridge and Hollow at 20 common separations from 1.10 to 3.00 Å. |
| Fig. 2, source records | [Top structures](static/input/dft_structures.xyz), [Top reference data](static/results/data/dft_reference.csv), [Bridge](registry/Bridge_20_configurations.xyz), [Hollow](registry/Hollow_20_configurations.xyz), [Hollow reference slabs](registry/Hollow_reference_slabs.xyz), [Top and Bridge subset](registry/Top_Bridge_DFT.csv) | Atomic coordinates, total energies and available forces. The two-registry subset is retained for compatibility with the existing analysis files. |
| Table 1 and Fig. 3 | [fit/Table_1_parameters.csv](fit/Table_1_parameters.csv), [fit/optimization_trace.csv](fit/optimization_trace.csv), [fit/model_curves_J_m2.csv](fit/model_curves_J_m2.csv), [fit/fit_metrics.csv](fit/fit_metrics.csv), [fit/compare_models.py](fit/compare_models.py) | Final C–Si parameters, objective history, energy curves and errors for the three potential models. |
| Section 3.1 and Fig. 5 | [Size series](size/README.md), [size statistics](size/Si_size_summary.csv), [block data](size/Si_size_block_statistics.csv) | Eight fixed-end geometries at 300 K. One trajectory per geometry and five 50 ps blocks per trajectory. |
| Section 2.2 and Fig. 6 | [nemd/in.lammps](nemd/in.lammps), [nemd/potential_Siterm.inc](nemd/potential_Siterm.inc), [transport/released_end_resistance.csv](transport/released_end_resistance.csv), [transport/released_seed1_diagnostics.csv](transport/released_seed1_diagnostics.csv) | Representative 300 K input, production pair assignments, three-seed thermal resistance and selected single-seed diagnostics. [Fig. 6(b)](transport/Fig6b_aligned_temperature_by_seed.csv) gives the aligned temperatures by seed. |
| Sections 2.2 and 3.2–3.3, Fig. 6(c,d) | [Static calculations](relaxation/README.md), [three-seed results](relaxation/NEMD/Fig6_gap_traction_three_seeds.csv), [verification script](relaxation/verify.py) | Rigid translation, atomic relaxation at fixed lateral dimensions and three-seed means and SDs. |
| Sections 2.2 and 3.2, Fig. S1 | [transport/bath_bias/](transport/bath_bias/), [summary_by_bias.csv](transport/bath_bias/summary_by_bias.csv), [Fig. S1](transport/bath_bias/linear_response.pdf) | Released-end tests at 250 and 450 K using 25, 50 and 100 K bath differences, with raw records, three-seed results, uncertainty estimates and reproduction scripts. |
| Figs. 7 and 8 | [spectra/inputs/](spectra/inputs/), [transport/band_statistics_by_seed.csv](transport/band_statistics_by_seed.csv), [transport/band_statistics.csv](transport/band_statistics.csv) | Released-end spectra at five temperatures, with PDOS band areas and PPR at 20.0 THz and across 18–25 THz. |
| Fig. 9 and the SHC method | [shc/cases/](shc/cases/), [shc/shc_core.py](shc/shc_core.py), [shc/self_test.py](shc/self_test.py), [transport/shc_all_band_contributions.csv](transport/shc_all_band_contributions.csv), [transport/shc_350_450K.csv](transport/shc_350_450K.csv) | The 11 SHC case inputs, force reconstruction, spectral normalization, numerical test and band conductances. |
| Fig. 10 and Section 3.3 | [transport/plot_data.csv](transport/plot_data.csv), [transport/resistance_contrasts.csv](transport/resistance_contrasts.csv), [transport/fit_window_sensitivity.csv](transport/fit_window_sensitivity.csv), [transport/stage_pressures_300K.csv](transport/stage_pressures_300K.csv) | Fixed- and released-end comparisons, the 40 resistance intervals, fitting-window sensitivity and 300 K stage averages. |
| Section 3.3 and Table 2 | [transport/potential_comparison_300K/](transport/potential_comparison_300K/) | Input files, potentials, analysis code and matched results for 18 runs. |
| Figs. 11 and 12 | [Spectral data](spectra/fixed/README.md), [120 seed records](transport/ppr_by_seed.csv), [condition means](transport/conditions.csv), [curves](transport/ppr_curves.csv), [bands](transport/ppr_band_differences.csv) | Mass-weighted PPR and overlap for all 40 conditions, frequency-resolved differences and selected bands. |

For the final Si-terminated C–Si model, the table lists the values printed in the manuscript and the full-precision values in [best_parameters.json](fit/best_parameters.json). The JSON description was inherited from the optimizer’s input template. [initial_parameters.json](fit/initial_parameters.json) contains the starting values. The production pair assignments and cutoff settings are in [potential_Siterm.inc](nemd/potential_Siterm.inc).

## Contents

| Directory | Data and purpose |
| --- | --- |
| `registry/` | Top, Bridge and Hollow energies and tractions at 20 common separations, Bridge and Hollow structures, the Hollow reference slabs, the [Fig. 2 plotting script](registry/plot_registry.py) and [Fig. 2](registry/Figure_2.png). |
| `static/` | DFT structures with energies, forces and validity flags, isolated reference slabs, the C–Si implementation, and the static Tersoff comparison. |
| `fit/` | Table 1 parameters, parameter bounds, source optimizer, LAMMPS template, final search trace, refitted Morse-only parameters, comparison tables and Fig. 3. |
| `relaxation/` | Transport-cell minimization and rigid scan, original records for Fig. 6(c,d) and numerical checks. |
| `nemd/` | Ordinary released-end 300 K LAMMPS case, including the model, group assignments, bath temperatures, potential tables and stress monitoring. |
| `shc/` | Eleven configured SHC cases, their LAMMPS inputs and force-reconstruction inputs, case-generation sources, numerical self-test and analysis scripts. |
| `size/` | Fixed-end size records, heat-exchange data, fitted temperature profiles and block-analysis program. |
| `spectra/` | Fifteen released-end spectra with metadata and 120 fixed-end spectra with a case index and verification script. |
| `transport/` | Resistance means and seed values where available, confidence intervals, stage pressures and tractions, fitting-window sensitivity, frequency-band statistics and integrated SHC data. |

The comparisons use a Si-terminated 3C-SiC(111)/diamond(111) interface. Distances are in Å, energies in eV or J m⁻² as labeled, frequencies in THz, tractions and pressures in GPa, resistances in m² K GW⁻¹ and conductances in GW m⁻² K⁻¹ unless otherwise specified. In the structure and potential inputs the three atom types are diamond C, SiC C and SiC Si, in that order. The potential files retain their bibliographic headers.

## Reproduce the size series and transport figures

From the root directory of the unzipped supplement, run the following commands with Python 3, NumPy, SciPy, pandas and Matplotlib.

```sh
python size/analyze_si_size.py --output size_recalculated
python plot_transport.py --output plots
python spectra/plot_released_ppr.py
```

The first script rebuilds the five [size tables](size/README.md) from profile and energy records. The second writes Figs. 5–7, 9 and 10 using the supplied tables and spectra. The third recalculates Fig. 8 and [the three-seed PPR table](spectra/FreeZ_PPR_mean_data.csv) from the 15 released-end spectra. Run in a working copy to keep original files unchanged.

For Fig. 5, variation is across five consecutive 50 ps blocks in each fixed-end trajectory. In Fig. 6, the 300 K released-end resistance is 0.872 m² K GW⁻¹. The temperature profiles in panel (b) use [three aligned profiles](transport/Fig6b_aligned_temperature_by_seed.csv) at each temperature and their [means and sample SDs](transport/Fig6b_temperature_mean_SD.csv). In Fig. 7, each band area is integrated first for each seed, then averaged over the three seeds. Total overlap rises from 0.465215 at 250 K to 0.483801 at 450 K, a relative increase of 4.0% using unrounded values. Figure 9 compares integrals and bath conductances from one trajectory per temperature. Figure 10 shows three-seed means. Its staircase follows the sign of the mean NVT pressure.

## Structural comparisons

Run `python relaxation/verify.py` from this directory with Python 3 and NumPy. The script checks both fitted minima on the original rigid Top path, the static transport calculations, and all 30 stage records behind Fig. 6(c,d). See [the calculation notes](relaxation/README.md) for the constraints and sign convention.

## Registry records and fitting data

The Top reference configurations are in `static/input/dft_structures.xyz`, which includes isolated slabs and additional frames beyond the fitting window. `static/results/data/dft_reference.csv` identifies the original frame, separation, reference energy, atomic-force status and area. The Si-terminated Top, Bridge and Hollow data in Fig. 2 span 1.10–3.00 Å. Bridge total energies and the normal-force sums on the upper 100 diamond atoms were checked against its 20 archived structures. The directly summed DFT atomic force divided by area is the traction in Fig. 2.

The [Hollow geometry at 1.46 Å](registry/Hollow_geometry_only.xyz) supplies the coordinates for Fig. 1. The energy and force records for this and the other 19 separations are in [Hollow_20_configurations.xyz](registry/Hollow_20_configurations.xyz).

In [Fig2_curves.csv](registry/Fig2_curves.csv), column 1 is the separation in Å. Columns 2–4 give the binding energy per area in J m⁻² for Top, Bridge and Hollow. Columns 5–7 give the normal traction in GPa in the same order. Symbols mark the 20 common separations for each registry. Lines connect consecutive points. The insets use the same data. Only the Top path enters the potential fit.

[Top_Bridge_Hollow_DFT.csv](registry/Top_Bridge_Hollow_DFT.csv) contains one row per registry and separation. The source and one-based frame columns refer to the original exports. The Bridge and Hollow subsets in this repository are ordered by increasing gap. Match the subsets to the table by registry and gap. The Hollow subset contains the original records from frames 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 23, 24, 25, 26, 27, 28, 44, 45 and 46 of `dft_duiduo3.xyz`. The two isolated slabs are the Si-terminated SiC slab and the diamond slab, in that order (source frames 54 and 55).

For Hollow, subtract the isolated-slab energies (−625.50281307 and −715.08092206 eV) from the interface energy, divide by the area of one interface (134.672953576579 Å²) and multiply by 16.02176634 to obtain J m⁻². For traction, sum the z components of the forces on the 100 diamond atoms, divide by the same area and multiply by 160.2176634 to obtain GPa. The 100 atoms with the highest z coordinates form the diamond slab. Positive traction denotes compression. For example, the 1.46 Å record gives −3.234894367 J m⁻² and −1.465374277 GPa.

The geometry generator set `geometry_only=T`, `energy_valid=F`, `force_valid=F` and `virial_valid=F` before the single-point calculations. The archived Hollow export retains these fields alongside `Config_type="NepTrain scf "`, numerical total energies and atomic forces. We preserve the source headers. We reproduced the plotted values from these energies and forces. The export does not include the electronic convergence history, so convergence could not be checked independently.

At 1.05 Å one Top frame has an invalid atomic force. The archived energy at that separation enters the calibration because the fit uses derivatives of the energies. It is outside the 20-point comparison in Fig. 3(c,d).

## Reproduce the static results

Run the following commands from the unzipped supplement directory. The post-processing uses Python 3, NumPy, SciPy, pandas and Matplotlib. Pillow is used by the archived figure/trajectory utilities.

```sh
python fit/compare_models.py
python fit/plot_fit.py
python registry/plot_registry.py
python transport/analyze_review.py
python shc/self_test.py
```

The five commands above were checked with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and Matplotlib 3.10.8. The resistance and band-statistics tables reproduced the archived numerical values. The fresh Morse-only fit reproduced the metrics at the precision reported in the paper. The full-precision reference values are in the archived CSV files.

The 22 Top-registry energies at 1.00–3.00 Å are referenced to the isolated slabs. The fit differentiates each energy curve on this same nonuniform grid. It uses the local three-point quadratic derivative at interior points and first-order one-sided differences at the boundaries. Normal traction in GPa equals −10 times the derivative of binding energy in J m⁻² with respect to separation in Å. A three-point local quadratic fit at the sampled well gives its position, depth and curvature.

The objective is `0.40 e_E + 0.30 e_F + 0.10 e_d + 0.10 e_W + 0.10 e_k`. Each energy or traction residual at separation d uses the weight `1 + 4 exp[-(d − d_eq,DFT)² / (2 × (0.35 Å)²)]`. Each weighted RMSE divides the sum of weighted squared errors by the sum of weights before taking the square root. The energy RMSE is normalized by the DFT well depth and the traction RMSE by the largest absolute DFT traction on the fit grid. The spacing error is divided by 0.05 Å. The well-depth and curvature errors are absolute relative errors. The full source implements lower bounds on denominators that are inactive for this dataset.

The historical Si-terminated search varied the C–Si Morse depth, inverse length, reference distance and dispersion damping radius. C₆ was fixed at 42.903798859 eV Å⁶. The search used bounded differential evolution with population size 24, mutation factor 0.70 and crossover probability 0.80. The requested budget was 504 candidate calls. `optimization_trace.csv` contains the 497 distinct numbered evaluations in the archived log. Running minima use these recorded evaluation numbers. Evaluation 313 first attained 0.0467264. The unrounded objective recomputed from the archived final energies is in `fit_metrics.csv`.

The Morse-only control uses the same DFT data, objective, cutoff and bounds for the three Morse parameters, with C₆ set to zero. Its score is obtained from the periodic pair sum. Two independent bounded searches were followed by local refinement. The code checks the direct pair sum against the archived Morse contribution, and the retained Morse + C₆ energies against the archived static-LAMMPS calculations. The comparison refers to these fitted parameter sets. `fit_metrics.csv` distinguishes weighted objective components from unweighted energy RMSE on the reporting grid. The Fig. 3(d) derivative is evaluated separately on the 20-point reporting grid for every model. The Tersoff comparison uses the parameter file in `static/tersoff/potentials/` for the static interfacial contribution.

With LAMMPS available, a new run of the specified search can be launched into a new directory. The argument to `--lammps` may be a serial binary or an MPI launch command.

```sh
python fit/run_search.py new_fit_run --lammps lmp
```

## NEMD and SHC

LAMMPS must provide the Tersoff, Vashishta, Morse, table and hybrid/overlay styles. The spectral workflow also needs the matching LAMMPS Python library. The ordinary NEMD example uses a 0.5 fs timestep, 300 K nominal temperature, 350 K and 250 K baths, and transverse zero-pressure relaxation. To run it in a working copy:

```sh
cd nemd
lmp -in in.lammps -log log.nemd
python normalize_energy.py
python analyze_stress.py
cd ..
```

The production C–Si model uses an energy-shifted Morse interaction and the shifted-force dispersion table. A short repulsive cross-interface C–C branch ends at 1.306923 Å. The starting rigid scan has no C–C pairs within this cutoff. See `nemd/potential_Siterm.inc` and the case-specific SHC force reconstruction inputs for the full assignment of atom types, pair styles and cutoffs.

For a representative SHC case, the following command runs initialization, force reconstruction checks, NEMD and spectral analysis. The output trajectory and logs are generated on the machine running LAMMPS. Use a fresh working copy of the case for a new simulation.

```sh
python shc/workflow.py shc/cases/FreeZ_T300K_seed1 --lmp lmp
```

An explicit MPI launcher can be supplied using `--launcher`. For an already completed case with its trajectory and log, specify `--post-only`. `shc/prepare_cases.py` can regenerate the case files using the supplied assets and templates. The main transport scan has five released-end temperatures. The separate SHC temperature scan has four (250, 300, 350 and 450 K) and one velocity seed per temperature. The remaining seven SHC cases have fixed ends.

The code in `shc/shc_core.py` reconstructs the cross-interface forces on the sampled atoms and combines the signed force–velocity cross spectra on both materials. It uses nonoverlapping Hann-windowed 5 ps blocks, a 2.5 fs sample interval, 0.2 THz bin spacing and a 200 THz Nyquist frequency. The one-sided density doubles interior positive frequencies and handles zero and Nyquist bins separately. The sum of the spectral bins is checked against the identically windowed time-domain power. Conductance divides the power density by area and the measured interfacial jump. The numerical self-test checks heat-flow sign, a 10 THz test peak, Parseval closure and unit conversion. `transport/shc_all_band_contributions.csv` gives the archived band integrals. Long production trajectories are generated by the case inputs and are not included in this package.

## Uncertainty, spectral weights and stress

`transport/analyze_review.py` regenerates the following tables directly from the supplied spectral data and resistance summaries.

- `band_statistics_by_seed.csv` and `band_statistics.csv` give the single 20.0 THz PPR bin, the equally weighted mean of 36 retained bins from 18.0 through 25.0 THz, side-specific PDOS band areas, peak diagnostics and overlap. The arithmetic bin mean is computed once per trajectory, followed by the mean and sample SD over three independent velocity seeds. The mass-weighted same-side PDOS must exceed 10⁻⁴ of its maximum in all three spectra. Each side is normalized by its own 0–200 THz spectral area and integrated by the trapezoidal rule with both band endpoints. The area-to-peak ratio is the integral over 25–32 THz divided by the maximum within the band for the same seed. It is an effective width of the full band feature.
- `resistance_contrasts.csv` contains all 40 comparisons. A positive difference means higher resistance under fixed ends. The within-condition sample size is three. An initial random stream was reused across groups, while subsequent replicates used different stream identifiers. For each contrast, form a two-sided 97.5% Student interval for each mean (2 degrees of freedom), then subtract opposite endpoints. Thus the half-width for the difference is `6.20535 × (SD_fixed + SD_released) / √3`. Under the within-condition normal approximation this Bonferroni construction gives at least 95% pointwise coverage regardless of cross-group dependence. It does not give simultaneous coverage over the 40 contrasts. The percentage change uses the ratio of means. Confidence limits in the table are for absolute differences.
- `fit_window_sensitivity.csv` widens the exclusion on either side of the interface from 10 to 15 Å, preserving the original 5 Å fixed-end and 10 Å released-end bath-edge margins. The window change alters any fixed-minus-released percentage by at most 1.05 percentage points. The counts within ±5% are 38/40 and 37/40 with the respective exclusions.

`stage_pressures_300K.csv` identifies the ensemble, seed(s), time window and observable for the two example gaps. NPT and NVT values cover the final 125 and 25 ps. Production values come from the 100 ps SHC trajectory with the same initial seed. Global normal pressure is the system virial pressure component. Local normal traction is the net cross-interface normal force on diamond divided by the area. The finite-bias temperature diagnostics and mean production plane spacings in `released_seed1_diagnostics.csv` refer to representative trajectories. Across-seed resistance means and SDs are in `released_end_resistance.csv`.

## Reproduce the 300 K comparison and fixed-end spectra

For Table 2, see [the input and analysis instructions](transport/potential_comparison_300K/README.md). The archive includes the fitted and Tersoff interactions, the common LAMMPS protocol and settings for 18 trajectories. For Figs. 11–12, see [the fixed-end spectral data](spectra/fixed/README.md). To verify these results without running LAMMPS, use the following commands from the root of this supplement.

```sh
python transport/potential_comparison_300K/reproduce/table2.py verify
python spectra/verify_fixed.py
```

The first command uses Python's standard library. The second uses NumPy, pandas and SciPy. They check the supplied results without modifying them.
