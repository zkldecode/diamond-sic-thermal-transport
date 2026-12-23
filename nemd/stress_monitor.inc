# One non-overlapping block mean per energy_every steps (default 5 ps).
# Time_ps is a block-mean simulation time; it resets with the original stages.
fix STRESS_OUT all ave/time ${profile_nevery} ${stress_nrepeat} ${energy_every} &
  v_StressTime c_Tmobile c_TEndZ v_Area v_PlaneGap v_PlaneCenter v_EndSpan &
  v_BoxLz v_BoxZlo c_IFDiamond[3] c_IFSiC[3] v_Pnormal v_Txz v_Tyz &
  v_ForceResidual v_Ucross v_ETotal v_COMz v_VCOMz &
  v_LowerBathMax v_UpperBathMin c_OutsideProfile &
  ave one file ${StressFile} format " %.12g" &
  title1 "# Raw cross-interface forces; Pnormal_GPa > 0 compression; no local virial-volume assumption." &
  title2 "# Step Time_ps Tmobile_K TEndZ_K Area_A2 PlaneGap_A PlaneCenter_A EndSpan_A BoxLz_A BoxZlo_A FzDiamond_eV_A FzSiC_eV_A Pnormal_GPa Txz_GPa Tyz_GPa ForceResidual_eV_A Ucross_eV Etotal_eV COMz_A VCOMz_A_ps LowerBathMax_A UpperBathMin_A MobileOutsideProfile"
