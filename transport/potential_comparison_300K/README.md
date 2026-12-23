# Matched interface-potential comparison at 300 K

[summary_by_model.csv](summary_by_model.csv) contains the six groups in Table 2. [seed_results.csv](seed_results.csv) contains the 18 trajectories, including the velocity and two thermostat seed identifiers. The cases are released ends and fixed ends at initial separations of 0.8 and 3.6 Å. Each condition was simulated with the Table 1 interface model and with the Tersoff interface model, using the same bulk potentials, setpoints and initial coordinates for the paired cases.

Resistance is the full 250 ps production estimate in m² K GW⁻¹. The NEMD tail values of spacing (Å) and normal traction (GPa, positive in compression) are averaged over the last 125 ps. SDs in Table 2 are across three seeds. [paired_difference.csv](paired_difference.csv) lists the within-seed Tersoff-minus-fitted differences. [archived_morse_R_300K.csv](archived_morse_R_300K.csv) gives the earlier fitted-model baselines for context. The released-end resistance mean in the original temperature scan is 0.872 m² K GW⁻¹, and the matched rerun gives 0.890 m² K GW⁻¹.

## LAMMPS inputs and verification

[reproduce/](reproduce/) contains the three starting structures and group definitions, two interaction files, the common LAMMPS driver and monitoring commands, four potential files, the exact per-seed run settings and the analysis code. The supplementary Python driver prepares local cases from the original input templates without a cluster scheduler. It does not launch LAMMPS or submit jobs.

Run these commands from the `reproduce` directory with Python 3.9 or later.

```sh
python table2.py verify
python table2.py prepare rerun
```

The first command checks the 18 random-seed assignments against the input files, recalculates resistance from each temperature jump and flux, and compares the grouped means and sample standard deviations of the resistance, spacing and normal traction with the archived values. The second command writes 18 self-contained working directories under a new directory called `rerun`. It requires no simulation software.

To repeat a simulation, use a LAMMPS build with the many-body Tersoff and Vashishta interactions as well as hybrid/scaled, hybrid/overlay, table and Morse pair styles. For example, to run one case with a locally configured LAMMPS executable, use

```sh
(cd rerun/tersoff/fixed0p8/seed1 && lmp -in in.nemd)
```

Each directory represents one production calculation with 13,940 atoms. Adapt the MPI launch to the available hardware. The directory hierarchy is `rerun/<model>/<case>/seed<n>`. The models are `morse` and `tersoff`, the cases are `free`, `fixed0p8` and `fixed3p6`, and the replicate numbers are 1 to 3. After all 18 simulations have completed, run the following command from the same `reproduce` directory.

```sh
python table2.py analyze rerun
```

The analysis uses the archived `scripts/analyze.py`. The new results are written under `rerun`, leaving the supplied CSV results in place. The assigned seeds match across the two potential models in each comparison. Processor layout and the LAMMPS build can influence individual trajectories.

The Tersoff contribution to the interfacial force is the force for the combined structure minus the two isolated-slab forces at identical instantaneous coordinates. The three terms have factors +1, −1 and −1 in `inputs/tersoff.inc`. Both models use the same separate intramaterial interactions. The `morse` label denotes the full fitted Morse + damped C₆ interaction with the short-range C–C repulsion. The global pressure column in the matched rerun files is separate from the three-seed scan in Fig. 10. Table 2 reports the mean local traction over the final 125 ps of production.
