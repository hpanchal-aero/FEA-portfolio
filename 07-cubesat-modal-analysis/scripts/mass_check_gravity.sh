#!/usr/bin/env bash
# Static 1 g gravity check of the total model mass: the reaction force at the fixed base must equal M g.
# Usage: CCX=/path/to/ccx bash scripts/mass_check_gravity.sh <modal case name, e.g. A_t2mm_h4_hr1p5_fixed>
set -u
CASE="${1:?give the modal case name}"
: "${CCX:?set CCX to the CalculiX 2.23 binary}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SRC="$ROOT/simulation/$CASE/$CASE.inp"
[ -f "$SRC" ] || { echo "missing $SRC"; exit 1; }

DIR="$ROOT/simulation/${CASE}_grav"
mkdir -p "$DIR"
# keep everything before the modal step, then append a static gravity step (g = 9810 mm/s^2 along -z)
sed '/^\*STEP/,$d' "$SRC" > "$DIR/${CASE}_grav.inp"
cat >> "$DIR/${CASE}_grav.inp" <<'EOF'
*STEP
*STATIC
*DLOAD
ALUMINIUM, GRAV, 9810., 0., 0., -1.
STEEL, GRAV, 9810., 0., 0., -1.
PAYLOAD, GRAV, 9810., 0., 0., -1.
*NODE PRINT, NSET=BASE, TOTALS=ONLY
RF
*END STEP
EOF

cd "$DIR" || exit 1
if ! "$CCX" -i "${CASE}_grav" > ccx.log 2>&1; then
  echo "ccx FAILED"; tail -30 ccx.log; exit 1
fi
echo "ccx finished"
grep -n -i -E "error|warning" ccx.log | head
grep -n -A 3 "total force" "${CASE}_grav.dat"
echo "expected total Fz = total mass (kg) x 9.81; for 1.330 kg this is 13.047 N"
