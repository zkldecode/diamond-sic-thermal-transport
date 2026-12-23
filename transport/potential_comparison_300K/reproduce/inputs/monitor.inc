# 100 equally spaced force/configuration samples in each 5 ps bin in production mode.
fix Monitor all ave/time ${sample} ${nsample} ${outfreq} &
  v_Gap v_Center v_Traction v_Pbox v_PallGPa v_Area v_LowerBath v_UpperBath &
  c_Nsi c_Nc v_Contact v_Residual v_ResidualAbs c_Tmobile v_EdgeCenter &
  ave one file ${stage}.dat format " %.13g" &
  title1 "# Non-overlapping means. Traction on diamond positive in compression." &
  title2 "# Step gap_A plane_center_A traction_GPa Pzz_thermo_GPa Pzz_all_GPa area_A2 lower_bath_max_A upper_bath_min_A nCSi nCC contact_fraction Fz_residual_eV_A abs_Fz_residual_eV_A Tmobile_K edge_center_A"
