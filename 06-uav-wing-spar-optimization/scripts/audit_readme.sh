#!/bin/bash
# Cross-check of the numbers quoted in README.md against the stored results files and the local working log (docs/amendments.md, not published); log-based checks are skipped when it is absent.
# Usage (project root): bash scripts/audit_readme.sh
OK=0
BAD=0
SKIP=0
chkF() {  # description, fixed string, file
  if [ ! -e "$3" ]; then SKIP=$((SKIP + 1)); echo "SKIPPED  $1  [$3 not present]"; return; fi
  if grep -qF -- "$2" "$3" 2>/dev/null; then OK=$((OK + 1)); echo "OK       $1"; else BAD=$((BAD + 1)); echo "MISSING  $1  [$2 in $3]"; fi
}
chkE() {  # description, extended regex, file
  if [ ! -e "$3" ]; then SKIP=$((SKIP + 1)); echo "SKIPPED  $1  [$3 not present]"; return; fi
  if grep -qE -- "$2" "$3" 2>/dev/null; then OK=$((OK + 1)); echo "OK       $1"; else BAD=$((BAD + 1)); echo "MISSING  $1  [$2 in $3]"; fi
}
OPT=results/v5_optimizer_v2_typ.txt
SPEC=${SPEC:-docs/amendments.md}
CS=results/constraint_sensitivity.txt

echo "--- headline table (optimizer file) ---"
chkF "Al2024T3 optimum 204.640 g N 2" "optimum 204.640 g at N 2" $OPT
chkF "Al7075T6 optimum 206.643 g N 2" "optimum 206.643 g at N 2" $OPT
chkF "Ti6Al4V optimum 257.527 g N 3" "optimum 257.527 g at N 3" $OPT
for v in 130.935 73.705 26.674 132.938 27.033 165.931 91.596 22.594 210.380 211.662 262.990 251.083 219.326 207.248; do chkF "optimizer file contains $v" "$v" $OPT; done
chkF "DE vs grid Al2024T3 -2.728" "-2.728 %" $OPT
chkF "DE vs grid Al7075T6 -2.371" "-2.371 %" $OPT
chkF "DE vs grid Ti6Al4V -2.077" "-2.077 %" $OPT
chkE "margins Al2024T3 1.942 1.874 4.962 1.857 1.001" "1\.942 +1\.874 +4\.962 +1\.857 +1\.001" $OPT
chkE "margins Al7075T6 2.848 1.85 4.871 1.808 1.001" "2\.848 +1\.85 +4\.871 +1\.808 +1\.001" $OPT
chkE "margins Ti6Al4V 3.788 2.213 7.727 4.284 1.001" "3\.788 +2\.213 +7\.727 +4\.284 +1\.001" $OPT
chkF "optimizer run time 3724 s" "3724 s" $OPT

echo "--- constraint-limit table ---"
for v in "+0.57" "+5.00" "+14.74" "+24.74" "+46.33" "+9.26" "+10.31" "+18.51" "-7.53" "-10.63" "-13.41" "-12.46"; do chkF "constraint table contains $v" "$v" $CS; done
chkF "relaxed DE optimum 179.136 g" "179.136" results/v5_optimizer_ltb2.3_Al2024T3.txt
chkF "grid size 392040 designs" "392040 designs" results/v5_grid_Al2024T3_typ_ltb2.3.txt

echo "--- local sensitivity ---"
chkF "opt204 bc elasticity +0.424" "+0.424" results/sens_oat_opt204.txt
chkF "Al7075T6 bc elasticity +0.426" "+0.426" results/sens_oat_al7075.txt
chkF "Ti6Al4V bc elasticity +0.415" "+0.415" results/sens_oat_ti64.txt
chkF "opt204 tcr/tct elasticity +0.245" "+0.245" results/sens_oat_opt204.txt
chkF "Al7075T6 tcr/tct elasticity +0.247" "+0.247" results/sens_oat_al7075.txt
chkF "Ti6Al4V tcr/tct elasticity +0.217" "+0.217" results/sens_oat_ti64.txt
chkF "opt204 tw elasticity +0.162" "+0.162" results/sens_oat_opt204.txt
chkF "Ti6Al4V tw elasticity +0.205" "+0.205" results/sens_oat_ti64.txt
chkF "opt204 xc elasticity +0.062" "+0.062" results/sens_oat_opt204.txt
chkF "Ti6Al4V xc elasticity +0.055" "+0.055" results/sens_oat_ti64.txt
chkF "opt204 N+1 mass +8.743 %" "+8.743" results/sens_oat_opt204.txt
chkF "Ti6Al4V N+1 mass +6.964 %" "+6.964" results/sens_oat_ti64.txt
chkF "opt204 tct +5 % margin 1.0013" "1.0013" results/sens_oat_opt204.txt
chkF "opt204 tct +5 % mass +1.223 %" "+1.223" results/sens_oat_opt204.txt

echo "--- CalculiX verification results ---"
chkF "baseline LTB ratio 2.461" "ratio 2.461" results/v4_shell_buckle.txt
chkF "gauge242 LTB ratio 2.327" "ratio 2.327" results/v4_shell_buckle.txt
chkF "opt204 no LTB mode in first six" "none in the first 6 modes" results/v4_shell_buckle.txt
chkF "opt204 mesh dependence +0.694 %" "+0.694 %" results/v4_shell_buckle.txt
chkF "baseline mesh dependence +0.160 %" "+0.160 %" results/v4_shell_buckle.txt
chkF "relaxed design FE lambda 1.647" "1.647" results/v4_shell_relaxed23.txt
chkF "design-section beam tip 26.6789" "26.6789" results/v4_shell_static.txt
chkF "idealised-section beam tip 25.4668" "25.4668" results/v4_shell_static.txt
chkF "solid tip -0.055 %" "0.055" results/v4_solid_static.txt
chkF "solid cap stress 0.638 %" "0.638" results/v4_solid_static.txt

echo "--- torque (A1) ---"
chkE "root torque 2202.5 N mm" "2202" results/a1_torque_report.txt
chkE "root moment 79106" "79106|7\.91" results/a1_torque_report.txt
chkE "2.78 %" "2\.78" results/a1_torque_report.txt

echo "--- numbers taken from the local working log ---"
chkE "V2 tip -0.117 %" "0\.117" $SPEC
chkE "V2 volume +0.018 %" "0\.018" $SPEC
chkE "web blind -0.34" "-0\.34" $SPEC
chkE "web blind +0.72" "\+0\.72" $SPEC
chkE "LTB design check 1.0108" "1\.0108" $SPEC
chkE "LTB lower bound 3.18" "3\.18" $SPEC
chkE "local cap ratio about 1.27" "1\.27" $SPEC
chkE "cap D5 range -2.04 to +0.63" "-2\.04 % to \+0\.63 %" $SPEC
chkF "S1 baseline stress max 0.890" "max |diff| 0.890 %" results/v4_shell_static.txt
chkF "S1 opt204 stress max 0.691" "max |diff| 0.691 %" results/v4_shell_static.txt
chkF "S1 gauge242 stress max 0.496" "max |diff| 0.496 %" results/v4_shell_static.txt
chkF "Pareto bound-limited below about 6 mm" "Below about 6 mm every front sits on design-variable bounds" $SPEC
chkF "Ti data sheet labels neither typical nor minimum" "labels them neither typical nor minimum" $SPEC
chkF "caption mode factor 3.5627" "3.5627" results/v4_shell_buckle.txt
chkF "caption mode factor 5.4519" "5.4519" results/v4_shell_buckle.txt
chkF "static display scale 100 mm" "STATIC_SHOW_MM = 100.0" scripts/plot_v4_pv.py

echo
echo "audit: $OK ok, $BAD missing, $SKIP skipped"
[ "$BAD" -eq 0 ]
