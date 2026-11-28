#!/bin/bash
# Cross-check of the numbers quoted in docs/report.md against the code, the stored results
# files and (when present) the author's local working log.
# Usage (project root): bash scripts/audit_report.sh
# The local log is docs/amendments.md (not published); override with LOG=path. Checks that read it
# are skipped when it is absent. Numbers shared with the README are audited by scripts/audit_readme.sh.
OK=0
BAD=0
SKIP=0
LOG=${LOG:-docs/amendments.md}
chkF() {  # description, fixed string, file
  if [ ! -e "$3" ]; then SKIP=$((SKIP + 1)); echo "SKIPPED  $1  [$3 not present]"; return; fi
  if grep -qF -- "$2" "$3" 2>/dev/null; then OK=$((OK + 1)); echo "OK       $1"; else BAD=$((BAD + 1)); echo "MISSING  $1  [$2 in $3]"; fi
}
chkG() {  # description, fixed string, file glob (several files allowed)
  if ! ls $3 >/dev/null 2>&1; then BAD=$((BAD + 1)); echo "MISSING  $1  [no files match $3]"; return; fi
  if cat $3 | grep -qF -- "$2"; then OK=$((OK + 1)); echo "OK       $1"; else BAD=$((BAD + 1)); echo "MISSING  $1  [$2 in $3]"; fi
}

echo "--- constants and formulas in the code (sections 3, 5, 6) ---"
chkF "web knock-down constant 14" "C_WEB = 14.0" scripts/local_buckling.py
chkF "cap knock-down slope 0.72" "S_CAP = 0.72" scripts/local_buckling.py
chkF "cap t/b limit 0.2" "TB_MAX = 0.2" scripts/local_buckling.py
chkF "web a/hw limit 2.8" "WEB_RATIO_MIN = 2.8" scripts/local_buckling.py
chkF "web tw/hw limit 0.1" "WEB_TB_MAX = 0.1" scripts/local_buckling.py
chkF "web shear coefficient 5.35" "5.35 + 4" scripts/local_buckling.py
chkF "LTB knock-down 0.92" "KNOCKDOWN = 0.92" scripts/ltb_design.py
chkF "LTB domain tc/bc 0.375" "TB_DOMAIN_MAX = 0.375" scripts/ltb_design.py
chkF "LTB domain L/hs 3" "LENGTH_RATIO_MIN = 3.0" scripts/ltb_design.py
chkF "evaluator stations 401" "NZ = 401" scripts/evaluate.py
chkF "rib thickness 1.5 mm" "RIB_T = 1.5" scripts/evaluate.py
chkF "NACA 0012 coefficient 0.2969" "0.2969" scripts/beam.py
chkF "DE restarts 3" "RESTARTS = 3" scripts/optimize.py
chkF "DE population multiplier 40" "POP_PROD = 40" scripts/optimize.py
chkF "DE penalty 1e4" "PENALTY = 1.0e4" scripts/optimize.py
chkF "DE feasibility target 1.0005" "MARGIN_TARGET = 1.0005" scripts/optimize.py
chkF "grid size 392,040" "392,040" scripts/grid_search.py

echo "--- results files (sections 8 to 10) ---"
chkG "LTB credit K 1.5 grid 194.546" "194.546" "results/v5_grid_Al2024T3_typ_ltb*.txt"
chkG "LTB credit K 2.0 grid 188.024" "188.024" "results/v5_grid_Al2024T3_typ_ltb*.txt"
chkG "LTB credit K 2.3 grid 182.160" "182.160" "results/v5_grid_Al2024T3_typ_ltb*.txt"
chkF "relaxed design cap-width elasticity 0.514" "0.514" results/sens_oat_relaxed23.txt
chkF "relaxed design root-cap elasticity 0.370" "0.370" results/sens_oat_relaxed23.txt
chkF "relaxed design tip-cap elasticity 0.120" "0.120" results/sens_oat_relaxed23.txt
chkF "sensitivity opt204: central LTB margin 1.0005" "1.0005" results/sens_oat_opt204.txt
chkF "sensitivity opt204: cap width -5 % margin 0.8646 (-13.6 %)" "0.8646" results/sens_oat_opt204.txt
chkF "sensitivity opt204: cap width +5 % margin 1.1504 (+15.0 %)" "1.1504" results/sens_oat_opt204.txt
chkF "sensitivity opt204: cap width -5 % mass -2.158 %" "-2.158" results/sens_oat_opt204.txt
chkF "sensitivity opt204: cap width +5 % mass +2.120 %" "+2.120" results/sens_oat_opt204.txt
chkF "sensitivity opt204: root cap +5 % margin 1.0567 (+5.6 %)" "1.0567" results/sens_oat_opt204.txt
chkF "sensitivity opt204: tip cap +5 % margin 1.0013 (+0.1 %)" "1.0013" results/sens_oat_opt204.txt
chkF "sensitivity opt204: cap thickness +5 % mass +1.223 %" "+1.223" results/sens_oat_opt204.txt
chkF "relaxed design tc/bc 0.37494" "0.37494" results/v4_shell_relaxed23.txt
chkF "torsion constant formula within 0.261 %" "0.261" results/v3a_j_series.txt

echo "--- numbers taken from the local working log (skipped when absent) ---"
chkF "Pareto unconstrained deflections 30.2, 30.8, 19.0" "30.2, 30.8 and 19.0 mm" $LOG
chkF "titanium heavier above 8 mm, lighter below 7 mm" "Ti is heavier than aluminium above about 8 mm and lighter below about 7 mm" $LOG
chkF "V1 error criterion 0.05 %" "below 0.05 %" $LOG
chkF "V1 order band" "[1.0, 2.5]" $LOG
chkF "V2 reference volume" "89910.4455" $LOG
chkF "V2 reference tip" "2.157189" $LOG
chkF "V2 tip criterion 0.25 %" "within 0.25 % of the reference" $LOG
chkF "V2 volume criterion 0.05 %" "within 0.05 % of the reference" $LOG
chkF "S1 tip criterion 3 %" "tip deflection within 3 %" $LOG
chkF "S1 stress criterion 5 %" "cap bending stress at z = 200 to 800 mm within 5 %" $LOG
chkF "S1 mesh criterion 2 %" "under 2 %" $LOG
chkF "S2 FE/beam criterion 0.95" "at least 0.95" $LOG
chkF "S2 classification threshold 0.8" "m_junction >= 0.8" $LOG
chkF "S3 shell criterion impossible by construction" "cannot be met by construction" $LOG
chkF "D10 rescoring range" "1.0100 to 1.1049" $LOG
chkF "blind B3 ratio 0.8873" "0.8873" $LOG
chkF "blind B1 ratio 0.5736" "0.5736" $LOG
chkF "web sweep failure -7.5" "-7.5" $LOG
chkF "cap run 1 failure -17" "-17" $LOG
chkF "LTB first run deficit 8.9 to 11.2 % (FE/formula at L = 100, 200, 300)" "-11.22, -9.90, -8.89" $LOG
chkF "cap deficit 7.2 % per 0.1 of t/b (b = 10 mm)" "7.2, 7.1, 7.2 and 7.4 % per mm" $LOG
chkF "first optimizer 4 of 12 trapped" "4 of 12" $LOG
chkF "solid nodes 10373 and 53191" "10373 and 53191" $LOG
chkF "solid elements 1400 and 8800" "1400 and 8800" $LOG
chkF "relaxed static tip difference +0.393 %" "+0.393 %" $LOG
chkF "relaxed mesh difference +0.400 %" "+0.400 %" $LOG
chkF "LTB segment end moment 1000 N mm" "M0 = 1000" $LOG

echo
echo "audit: $OK ok, $BAD missing, $SKIP skipped"
[ "$BAD" -eq 0 ]
