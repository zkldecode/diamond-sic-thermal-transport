# Interplanar spacing and normal traction

These files support Sections 2.1, 2.2 and 3.2–3.3 and Fig. 6(c,d).

## Reproduce the numerical comparisons

Run `python verify.py` with Python 3 and NumPy. The script reads the saved results only. Compare its output against `verified.txt`. To keep the original files intact, use a separate copy of the directory for any optional LAMMPS rerun.

| System | Method and constraints | Mean plane distance (Å) |
|---|---|---:|
| Original 196-atom Top | Frozen DFT scan | 1.4597 |
| Same Top | Frozen Morse + damped C6 scan | 1.4601 |
| 13,940-atom transport cell | Rigid translation at fixed lateral dimensions | 1.3940 |
| Same transport cell | Static minimization at the same lateral dimensions | 1.0538 |
| Fig. 6(c) | Released-end NEMD, range of the five three-seed means | 1.057–1.107 |

Only the two static transport calculations isolate relaxation within one classical model at fixed lateral dimensions. Their difference is 0.3402 Å. The original Top slab and transport cell differ in local coordination, size and lateral cell. The frozen-path agreement cannot establish the accuracy of the relaxed structure.

## Contents and methods

- `frozen_Top/` contains the 22 energies from the fitting table in `../fit/` and the original Top geometry at 1.46 Å in LAMMPS format. Three-point polynomial fits use 1.42, 1.46 and 1.50 Å. The initial nearest-neighbor count in each material is one per contact atom for Top and three for the transport cell. Cutoffs are 1.85 Å for diamond C–C and 2.25 Å for SiC Si–C. These counts refer to the starting structures.
- `transport_static/` contains the 20 nm cell from the NEMD input in Supplementary Data S1. Both static calculations start from the same coordinates. The lateral lengths stay at 21.5384 and 23.6131 Å. The interface spacing is the difference in the mean heights of the original 90 diamond C and 64 Si contact atoms, with one interface. This differs from the minimum vertical gap reported by GapZ. Normal traction in GPa equals the sum of all diamond z forces in eV/Å divided by the in-plane area in Å² and multiplied by 160.2176634. Positive values mean compression.
- The rigid scan translates diamond along the normal with internal coordinates unchanged. Linear interpolation of tractions at 1.39402 and 1.39403 Å gives a zero at 1.3940255 Å. The energy minimum is consistent with this crossing. The conjugate-gradient minimization uses the same potentials, no heat baths and no barostat. The 616 end atoms have fixed x and y and free z. The other atoms move freely. The first minimization reached its iteration cap. The second reached a total free-force norm of 9.23 × 10⁻⁷ eV/Å. The final unmasked forces are read after a zero-step evaluation. The maximum free force is 1.30 × 10⁻⁷ eV/Å or less. The contact-plane height standard deviations are 0.166 Å (C) and 0.109 Å (Si). At the same mean spacing of 1.0538 Å, rigid and relaxed configurations have tractions of +494.71 GPa and approximately 0 GPa. The rigid value represents artificial compression with no internal relaxation.
- `NEMD/` contains the Fig. 6 averages over the final 125 ps and the separate Table 2 results from Supplementary Data S1. Table 2 used different runs. For the two fixed-end Morse + C6 cases at 300 K, the steady spacing, load and effective contact state all changed. A difference of 0.0078 m² K/GW in mean resistance cannot bound the systematic error due to the potential.
- `diagnostic/` contains separate classical tests. The 196-atom slab with three neighbors per contact atom yielded 1.0683 Å. The original one-neighbor Top slab (top196) failed to converge and exhibited layer crossing. Its final dump is for diagnosis only and is excluded from all reported equilibrium data. The 196-atom three-neighbor slab differs from the original Top slab. The classical tests cannot demonstrate DFT slab-thickness convergence.

## Reproducibility details

The folder `NEMD/raw/` contains two files for each of 15 trajectories. For each stage and seed, the final 25 records, spaced 5 ps apart, give the mean over the last 125 ps. The columns used are `PlaneGap_A` and `Pnormal_GPa`. We take the arithmetic mean and sample standard deviation across three seed means per temperature and stage. The script checks all per-seed and aggregate values against `NEMD/Fig6_gap_traction_three_seeds.csv`. The fixed-end results use the separate 300 K comparison in Table 2.

## Optional rerun of the classical transport checks

Only for reproduction. From a copy of `transport_static/` run the following three independent commands with an appropriate LAMMPS binary.

```bash
lmp -log rigid.log -in in.rigid
lmp -log rigid_detail.log -in in.rigid_detail
lmp -log log.lammps -in in.0K
```

The transport cell calculations used LAMMPS 22 Jul 2025 Update 4 on one CPU rank. The comments about nominal temperature and seeds are inherited from the NEMD template. These three runs use no temperature driving. The table warning concerns one of 4,000 entries near a force extremum at 3.594 Å. The original potential file was kept unchanged. The no-integrator message occurs during static evaluations. No thermo pressure is used for traction. For optional diagnostic runs copy `potential_Siterm.inc` and `potentials/` from `transport_static/` into the chosen diagnostic subdirectory and run `lmp -in in.relax` there.
