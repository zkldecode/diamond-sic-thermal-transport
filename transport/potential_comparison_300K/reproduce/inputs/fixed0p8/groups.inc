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

# Permanent initial plane membership, as in the archived stress monitor.
group PlaneSiC id 107 108 267 268 427 428 587 588 747 748 907 908 1067 1068 1227 1228 1387 1388 1547 1548 1707 1708 1867 1868 2027 2028 2187 2188 2347 2348 2507 2508 2667 2668 2827 2828 2987 2988 3147 3148 3307 3308 3467 3468 3627 3628 3787 3788 3947 3948 4107 4108 4267 4268 4427 4428 4587 4588 4747 4748 4907 4908 5067 5068
group PlaneDiamond id 5251 5252 5447 5448 5643 5644 5839 5840 6035 6036 6231 6232 6427 6428 6623 6624 6819 6820 7015 7016 7211 7212 7407 7408 7603 7604 7799 7800 7995 7996 8191 8192 8387 8388 8583 8584 8779 8780 8975 8976 9171 9172 9367 9368 9563 9564 9759 9760 9955 9956 10151 10152 10347 10348 10543 10544 10739 10740 10935 10936 11131 11132 11327 11328 11523 11524 11719 11720 11915 11916 12111 12112 12307 12308 12503 12504 12699 12700 12895 12896
group PlaneDiamond id 13091 13092 13287 13288 13483 13484 13679 13680 13875 13876
