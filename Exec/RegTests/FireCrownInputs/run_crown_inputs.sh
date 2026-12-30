#!/bin/bash
# Crown fire inputs of the fire layer, read from the first [FIRE] line of one-step
# runs of inputs_crown (timber litter, uniform 8 m/s wind, 1-h moisture 8 %, 10-h
# moisture 10 %, Cruz rate at a fixed 10 m wind of 30 km/h, CBD 0.2 kg/m3).
#
#   [MPIRUN="mpirun -np 1"] ./run_crown_inputs.sh /path/to/flare
#
#   1. The crowned cells spread at Cruz, Alexander and Wakimoto's (2005) rate with
#      the fine dead (1-h) moisture: 11.02 * 30^0.9 * 0.2^0.19 * exp(-0.17 * 8) / 60
#      m/s. Until December 2026 the 10-h moisture was read (0.71 of this rate).
#   2. The same with erf.fire.moisture_dynamic, where the rate reads the cell's
#      1-h class (within 0.1 %: the class has moved for one step of 0.125 s).
#   3. The fireline intensity of a crowned cell holds the canopy: halving the
#      canopy depth lowers the largest intensity by h_c * CBD * (10 - 5) * R.
#      Until December 2026 the canopy was left out and the two were equal.
#   4. With crown.use_passive_blend and a surface fire below Van Wagner's (1977)
#      critical intensity, the rate and the intensity are those of the run
#      without a canopy. Until December 2026 the rate was raised by
#      (I / I_0)^(2/3) of the way to the crown rate.
#   5. With crown.use_passive_blend above the critical intensity the rate is the
#      crown rate.
#   6. A crowned run restarted at step 3 prints the same [FIRE] line at step 6 as
#      the straight run: the canopy term is rebuilt from checkpointed fields.
#   7. The canopy term takes the crown rate, the rate of the crown heat release,
#      not the cell's rate of spread: the same checkpoint restarted with
#      crown.use_passive_blend and the high canopy base leaves the crowned cells
#      at the surface rate, and the largest intensity is the surface run's plus
#      h_c CBD 10 R_crown.
set -u
EXE=${1:?usage: run_crown_inputs.sh /path/to/flare}
shift || true
run() { ${MPIRUN:-} "$EXE" inputs_crown $2 > "crown_$1.log" 2>&1 \
          || { echo "run $1 failed (see crown_$1.log)"; tail -20 "crown_$1.log"; exit 1; }; }

CBH_LOW=0.5     # I_0 = (0.010 * 0.5 * 3050)^1.5 = 59.6 kW/m: the surface fire crowns
CBH_HIGH=30.0   # I_0 = (0.010 * 30 * 3050)^1.5 = 27678 kW/m: it does not
ON="erf.fire.crown.enable=true"
run surface  "erf.fire.crown.enable=false"
run crown10  "$ON erf.fire.crown.canopy_base_ht=$CBH_LOW erf.fire.crown.canopy_depth=10.0"
run crown5   "$ON erf.fire.crown.canopy_base_ht=$CBH_LOW erf.fire.crown.canopy_depth=5.0"
run dynamic  "$ON erf.fire.crown.canopy_base_ht=$CBH_LOW erf.fire.crown.canopy_depth=10.0 erf.fire.moisture_dynamic=true"
run below    "$ON erf.fire.crown.canopy_base_ht=$CBH_HIGH erf.fire.crown.canopy_depth=10.0 erf.fire.crown.use_passive_blend=true"
run above    "$ON erf.fire.crown.canopy_base_ht=$CBH_LOW erf.fire.crown.canopy_depth=10.0 erf.fire.crown.use_passive_blend=true"
rm -rf crown_chk0000?
CROWN10="$ON erf.fire.crown.canopy_base_ht=$CBH_LOW erf.fire.crown.canopy_depth=10.0"
run straight "$CROWN10 max_step=6"
run chk      "$CROWN10 max_step=3 erf.check_int=3 erf.check_file=crown_chk"
run restart  "$CROWN10 max_step=6 erf.restart=crown_chk00003"
run lapsed   "$ON erf.fire.crown.canopy_base_ht=$CBH_HIGH erf.fire.crown.canopy_depth=10.0 erf.fire.crown.use_passive_blend=true max_step=4 erf.restart=crown_chk00003"

ros1() { grep '^\[FIRE\] t=' "crown_$1.log" | head -1 | sed 's/.*max_ROS=\([^ ]*\) .*/\1/'; }
int1() { grep '^\[FIRE\] t=' "crown_$1.log" | head -1 | sed 's/.*I_B_max=\([^ ]*\) .*/\1/'; }

# every value read must be a positive number, or the check fails (an empty value
# would otherwise compare as a string and pass)
num() { awk -v x="$1" 'BEGIN { print (x ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/ && x + 0 > 0) ? 1 : 0 }'; }
status=0
check() { if [ "$2" = "1" ]; then echo "  $1: PASS"; else echo "  $1: FAIL"; status=1; fi; }
for r in surface crown10 crown5 dynamic below above; do
    for v in "$(ros1 $r)" "$(int1 $r)"; do
        [ "$(num "$v")" = "1" ] || { echo "  a value read from crown_$r.log is missing or not positive: '$v'"; echo "SOME CHECKS FAILED"; exit 1; }
    done
done
reldiff() { awk -v a="$1" -v b="$2" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; printf "%.2e", d }'; }
le()      { awk -v a="$1" -v b="$2" 'BEGIN { print (a ~ /^[0-9.]+([eE][-+]?[0-9]+)?$/ && a + 0 <= b + 0) ? 1 : 0 }'; }

# 1. Cruz et al. (2005) with the 1-h moisture of 8 %, in m/s
cruz=$(awk 'BEGIN { printf "%.12g", 11.02 * exp(0.9 * log(30.0)) * exp(0.19 * log(0.2)) * exp(-0.17 * 8.0) / 60.0 }')
d=$(reldiff "$(ros1 crown10)" "$cruz")
check "crowned cells spread at the Cruz rate with the 1-h moisture ($(ros1 crown10) vs $cruz m/s, rel. diff $d)" "$(le "$d" 1e-6)"
# the surface rate must be well below it, or the check above says nothing
check "the surface rate $(ros1 surface) m/s is below half the crown rate" \
      "$(awk -v s="$(ros1 surface)" -v c="$cruz" 'BEGIN { print (s + 0 < 0.5 * c) ? 1 : 0 }')"

# 2. dynamic moisture reads the cell's 1-h class
d=$(reldiff "$(ros1 dynamic)" "$cruz")
check "with moisture_dynamic the rate reads the 1-h class ($(ros1 dynamic) m/s, rel. diff $d, want <= 1e-3)" "$(le "$d" 1e-3)"

# 3. canopy in the fireline intensity: h_c = 8000 BTU/lb * 2.326 = 18608 kJ/kg
dI=$(awk -v a="$(int1 crown10)" -v b="$(int1 crown5)" 'BEGIN { printf "%.12g", a - b }')
dI_ref=$(awk -v r="$cruz" 'BEGIN { printf "%.12g", 8000.0 * 2.326 * 0.2 * (10.0 - 5.0) * r }')
d=$(reldiff "$dI" "$dI_ref")
check "5 m more canopy adds h_c CBD 5 R to the largest intensity ($dI vs $dI_ref kW/m, rel. diff $d)" "$(le "$d" 1e-6)"
# and the canopy of 10 m is all of it above the surface term: I - 2 dI is the
# surface intensity h w0 R at the crown rate, the surface run's scaled by the rates
Is_ref=$(awk -v i="$(int1 surface)" -v rs="$(ros1 surface)" -v r="$(ros1 crown10)" 'BEGIN { printf "%.12g", i * r / rs }')
Is=$(awk -v a="$(int1 crown10)" -v d="$dI_ref" 'BEGIN { printf "%.12g", a - 2.0 * d }')
d=$(reldiff "$Is" "$Is_ref")
check "the rest is the surface fuel at the crown rate ($Is vs $Is_ref kW/m, rel. diff $d)" "$(le "$d" 1e-6)"

# 4. below the critical intensity the option leaves the surface fire alone
I0=$(awk -v c="$CBH_HIGH" 'BEGIN { b = 0.010 * c * (460.0 + 25.9 * 100.0); printf "%.12g", b * sqrt(b) }')
frac=$(awk -v i="$(int1 surface)" -v i0="$I0" 'BEGIN { printf "%.3f", i / i0 }')
check "the surface intensity $(int1 surface) kW/m is between 0.2 and 0.9 of I_0 = $I0 kW/m (ratio $frac)" \
      "$(awk -v f="$frac" 'BEGIN { print (f + 0 > 0.2 && f + 0 < 0.9) ? 1 : 0 }')"
check "below I_0 the rate is the surface rate ($(ros1 below) vs $(ros1 surface) m/s)" \
      "$([ "$(ros1 below)" = "$(ros1 surface)" ] && echo 1 || echo 0)"
check "below I_0 the intensity is the surface intensity ($(int1 below) vs $(int1 surface) kW/m)" \
      "$([ "$(int1 below)" = "$(int1 surface)" ] && echo 1 || echo 0)"

# 5. at or above it the rate is the crown rate
d=$(reldiff "$(ros1 above)" "$cruz")
check "above I_0 the option gives the crown rate ($(ros1 above) m/s, rel. diff $d)" "$(le "$d" 1e-6)"

# 6. restart: the last [FIRE] line (rate, heat flux, intensity, flame length)
last() { grep '^\[FIRE\] t=' "crown_$1.log" | tail -1; }
n_s=$(grep -c '^\[FIRE\] t=' crown_straight.log)
check "the straight run printed 6 [FIRE] lines ($n_s)" "$([ "$n_s" = "6" ] && echo 1 || echo 0)"
check "the restarted run's last [FIRE] line equals the straight run's" \
      "$([ -n "$(last straight)" ] && [ "$(last straight)" = "$(last restart)" ] && echo 1 || echo 0)"
Ilast=$(last straight | sed 's/.*I_B_max=\([^ ]*\) .*/\1/')
check "the canopy is still in the intensity at step 6 ($Ilast kW/m, above $dI_ref)" \
      "$(awk -v a="$Ilast" -v b="$dI_ref" 'BEGIN { print (a + 0 > b + 0) ? 1 : 0 }')"

# 7. crowned cells back at the surface rate: the canopy still burns at the crown rate
Ilap=$(last lapsed | sed 's/.*I_B_max=\([^ ]*\) .*/\1/')
[ "$(num "$Ilap")" = "1" ] || { echo "  no intensity read from crown_lapsed.log: '$Ilap'"; echo "SOME CHECKS FAILED"; exit 1; }
Rlap=$(last lapsed | sed 's/.*max_ROS=\([^ ]*\) .*/\1/')
[ "$(num "$Rlap")" = "1" ] || { echo "  no rate read from crown_lapsed.log: '$Rlap'"; echo "SOME CHECKS FAILED"; exit 1; }
check "the crowned cells are back near the surface rate ($Rlap m/s, within 2 % of $(ros1 surface))" "$(le "$(reldiff "$Rlap" "$(ros1 surface)")" 2e-2)"
# the surface term at this run's own rate (the wind has moved a little in four steps)
Ilap_ref=$(awk -v i="$(int1 surface)" -v rs="$(ros1 surface)" -v rl="$Rlap" -v r="$cruz" 'BEGIN { printf "%.12g", i * rl / rs + 8000.0 * 2.326 * 0.2 * 10.0 * r }')
d=$(reldiff "$Ilap" "$Ilap_ref")
check "a crowned cell at the surface rate keeps the canopy term at the crown rate ($Ilap vs $Ilap_ref kW/m, rel. diff $d)" "$(le "$d" 1e-6)"

[ $status -eq 0 ] && echo "ALL PASS" || echo "SOME CHECKS FAILED"
exit $status
