# Bath/fixed thicknesses are in Angstrom and independent of profile binning.
# Requires the prepared three-type model and runtime.inc.
# z is nonperiodic and is not barostatted, so these z regions stay fixed.
group Diamond type 1
group SiC type 2 3

variable Z1 equal $(zlo:%.17g)
variable Z2 equal $(zhi:%.17g)
variable Len equal v_Z2-v_Z1
variable Dz equal v_Len/v_n_layers
variable Dscale equal 1.0/v_n_layers
variable BL1 equal v_Z1+v_fixed_width_A
variable BL2 equal v_Z1+v_fixed_width_A+v_bath_width_A
variable BR1 equal v_Z2-v_fixed_width_A-v_bath_width_A
variable BR2 equal v_Z2-v_fixed_width_A

region fixed_L_region block INF INF INF INF INF ${BL1} units box
region fixed_R_region block INF INF INF INF ${BR2} INF units box
region bath_lower_region block INF INF INF INF ${BL1} ${BL2} units box
region bath_upper_region block INF INF INF INF ${BR1} ${BR2} units box
group fixed_L region fixed_L_region
group fixed_R region fixed_R_region
group Fixed union fixed_L fixed_R
group mobile subtract all Fixed
group bath_lower_raw region bath_lower_region
group bath_upper_raw region bath_upper_region
# Remove atoms exactly on an inclusive fixed/bath boundary from the bath.
group bath_lower subtract bath_lower_raw Fixed
group bath_upper subtract bath_upper_raw Fixed
if "${sic_is_lower} == 1" then "group Hot union bath_lower" "group Cold union bath_upper"
if "${sic_is_lower} == 0" then "group Hot union bath_upper" "group Cold union bath_lower"

if "$(count(fixed_L)) == 0 || $(count(fixed_R)) == 0" then &
  "print 'ERROR: an end group is empty; inspect the box and layer widths.'" "quit 1"
if "$(count(Hot)) == 0 || $(count(Cold)) == 0 || $(count(mobile)) == 0" then &
  "print 'ERROR: an integration/thermostat group is empty.'" "quit 1"
print "Group counts: mobile=$(count(mobile):%.0f), fixed=$(count(Fixed):%.0f), hot=$(count(Hot):%.0f), cold=$(count(Cold):%.0f)"
