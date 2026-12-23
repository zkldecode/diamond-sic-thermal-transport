# For this potential only: bulk potentials act within disjoint material groups.
# Summing raw forces over a WHOLE material cancels internal forces; the result
# is the cross-interface interaction force. store/force must precede setforce
# and all thermostats. Its values are sampled during MD, not minimization.
compute IFDiamond Diamond reduce sum f_RawForces[1] f_RawForces[2] f_RawForces[3]
compute IFSiC SiC reduce sum f_RawForces[1] f_RawForces[2] f_RawForces[3]
compute ZPlaneDiamond PlaneDiamond reduce ave z
compute ZPlaneSiC PlaneSiC reduce ave z
compute ZEndLower fixed_L reduce ave z
compute ZEndUpper fixed_R reduce ave z
compute TEndZ Fixed temp/partial 0 0 1
compute_modify TEndZ extra/dof 0
compute KEall all ke
variable ETotal equal pe+c_KEall
variable Area equal lx*ly
variable NormalSign equal 2*v_sic_is_lower-1
variable PlaneGap equal v_NormalSign*(c_ZPlaneDiamond-c_ZPlaneSiC)
variable PlaneCenter equal 0.5*(c_ZPlaneDiamond+c_ZPlaneSiC)
variable EndSpan equal c_ZEndUpper-c_ZEndLower
# eV/Angstrom^3 -> GPa. Positive normal traction means compression.
variable Pnormal equal v_NormalSign*c_IFDiamond[3]/v_Area*160.2176634
variable Txz equal v_NormalSign*c_IFDiamond[1]/v_Area*160.2176634
variable Tyz equal v_NormalSign*c_IFDiamond[2]/v_Area*160.2176634
variable ForceResidual equal c_IFDiamond[3]+c_IFSiC[3]
variable Ucross equal c_Emorse+c_Edisp
variable StressTime equal step*dt
variable BoxLz equal lz
variable BoxZlo equal zlo
variable COMz equal xcm(all,z)
variable VCOMz equal vcm(all,z)
variable LowerBathMax equal bound(bath_lower,zmax)
variable UpperBathMin equal bound(bath_upper,zmin)
variable OutsideProfile atom (z<v_Z1)||(z>v_Z2)
compute OutsideProfile mobile reduce sum v_OutsideProfile
