# Direct Si-terminated 3C-SiC/diamond interface; NO graphene interlayer.
# Include AFTER read_data, with exactly these three atom types:
#   1 = diamond carbon; 2 = SiC carbon; 3 = SiC silicon.
# All paths below are relative to the LAMMPS working directory.
# Minimal MD trial: retain the Si-terminal C-Si fit and give C-C a
# truncated, energy-shifted Morse REPULSIVE branch. No ZBL is used.
# The C-C core is a new unvalidated extension, not part of the Siterm fit.

mass 1 12.0107
mass 2 12.0107
mass 3 28.0855

pair_style hybrid/overlay tersoff vashishta morse 12.0 table linear 4000

# Internal many-body interactions, on disjoint material atom types.
pair_coeff * * tersoff potentials/C_Tersoff_sp3_Shi2021.tersoff C NULL NULL
pair_coeff * * vashishta potentials/SiC_Vashishta_2007.vashishta NULL C Si

# Cross-material C-C: cutoff = the existing r0, not the global 12 A.
# With shift yes below: U = D0*(exp[-alpha*(r-r0)]-1)^2 for r < r0,
# U = 0 for r >= r0. Energy and force vanish at the cutoff.
# Existing C-C D0/alpha/r0 are trial values, not validated Si-terminal data.
# Do NOT add DISP_CC or DISP_ZERO for this pair; no table is needed here.
pair_coeff 1 2 morse 3.67509216732702 2.70494035254935 1.306923208242131 1.306923208242131

# Active diamond-C / SiC-Si cross interaction: Morse + damped C6.
pair_coeff 1 3 morse 0.7413292501053905 2.7640854286830927 1.7332717298932778 12.0
pair_coeff 1 3 table potentials/best_dispersion.table DISP_CSI 12.0

# Required for the C-C repulsive branch; C-Si retains its original shift.
# The C-Si dispersion table already includes its own energy/force shift.
pair_modify pair morse shift yes
