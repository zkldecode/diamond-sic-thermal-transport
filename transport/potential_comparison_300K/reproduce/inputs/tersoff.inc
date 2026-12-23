# Same subtractive coupling used in run_binding_tersoff.py, differentiated at
# the CURRENT positions at every force call. The scales are constant.
mass 1 12.0107
mass 2 12.0107
mass 3 28.0855
pair_style hybrid/scaled 1.0 tersoff 1.0 vashishta 1.0 tersoff -1.0 tersoff -1.0 tersoff
pair_coeff * * tersoff 1 potentials/C_Tersoff_sp3_Shi2021.tersoff C NULL NULL
pair_coeff * * vashishta potentials/SiC_Vashishta_2007.vashishta NULL C Si
pair_coeff * * tersoff 2 potentials/SiC_from_upload.tersoff C C Si
pair_coeff * * tersoff 3 potentials/SiC_from_upload.tersoff C NULL NULL
pair_coeff * * tersoff 4 potentials/SiC_from_upload.tersoff NULL C Si
