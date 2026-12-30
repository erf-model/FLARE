#!/bin/bash
# Launch chance and landing stamp of the Albini spotting model, read from the
# [FIRE SPOTTING] line of every pass of inputs_spot_launch (short grass, 8 m/s,
# 25 m fire cells, a fire growing from a 100 m circle for 100 s).
#
#   [MPIRUN="mpirun -np 2"] ./run_spot_launch.sh /path/to/flare
#
#   1. With erf.fire.spotting.launch_rate the number of brands launched over the
#      run is rate x (sum over the passes of the fireline length x the time of a
#      pass), within four standard deviations of a Poisson count, for a pass of
#      one step of 0.5 s, of one step of 0.25 s, and of two steps of 0.5 s.
#      P_catch = 0 keeps the brands from igniting, so the three runs follow the
#      same fire.
#   2. With P_base alone the count follows the number of passes: the run with
#      half the step launches twice the brands.
#   3. With spot_radius = 5 m, a fifth of the cell, every accepted landing burns
#      the cell it falls in: the cells flagged as spot ignitions in
#      fire_stats.csv are at least half the accepted landings. Until December
#      2026 only a landing within 5 m of its cell centre stamped anything (1 in 8).
set -u
EXE=${1:?usage: run_spot_launch.sh /path/to/flare}
shift || true
EXTRA="$*"      # further arguments go to every run (amrex.* run-time flags)
run() { rm -f fire_stats.csv "spot_$1.csv"
        ${MPIRUN:-} "$EXE" inputs_spot_launch $2 $EXTRA > "spot_$1.log" 2>&1 \
          || { echo "run $1 failed (see spot_$1.log)"; tail -20 "spot_$1.log"; exit 1; }
        [ -f fire_stats.csv ] && mv fire_stats.csv "spot_$1.csv"; }

RATE=0.004
NOFIRE="erf.fire.spotting.P_catch=0"
run rate       "erf.fire.spotting.launch_rate=$RATE $NOFIRE erf.fire.spotting.spotting_interval=1"
run rate_dt    "erf.fire.spotting.launch_rate=$RATE $NOFIRE erf.fire.spotting.spotting_interval=1 erf.fixed_dt=0.25 max_step=400"
run rate_two   "erf.fire.spotting.launch_rate=$RATE $NOFIRE erf.fire.spotting.spotting_interval=2"
run pbase      "erf.fire.spotting.P_base=0.05 $NOFIRE erf.fire.spotting.spotting_interval=1"
run pbase_dt   "erf.fire.spotting.P_base=0.05 $NOFIRE erf.fire.spotting.spotting_interval=1 erf.fixed_dt=0.25 max_step=400"
run small      "erf.fire.spotting.P_base=0.05 erf.fire.spotting.spot_radius=5.0 erf.fire.spotting.spotting_interval=1"

# sum of a key=value field over the [FIRE SPOTTING] lines of a log
total() { grep '^\[FIRE SPOTTING\] launch_cells=' "spot_$1.log" | sed -n "s/.* $2=\([^ ]*\).*/\1/p" | awk '{ s += $1 } END { printf "%.10g", s + 0 }'; }
passes() { grep -c '^\[FIRE SPOTTING\] launch_cells=' "spot_$1.log"; }
status=0
check() { if [ "$2" = "1" ]; then echo "  $1: PASS"; else echo "  $1: FAIL"; status=1; fi; }
# 1 when |a - b| <= tol and both are numbers
near() { awk -v a="$1" -v b="$2" -v t="$3" 'BEGIN { ok = (a ~ /^[0-9.eE+-]+$/ && b ~ /^[0-9.eE+-]+$/ && t ~ /^[0-9.eE+-]+$/); d = a - b; if (d < 0) d = -d; print (ok && d <= t) ? 1 : 0 }'; }

# 1. the rate: expected count = rate x sum(front_length) x pass time; the chance
#    of a second brand from a cell in one pass (rate x 25 m x pass time / 2, at
#    most 5 %) is left in the tolerance of 4 sqrt(expected)
for r in rate:0.5:200 rate_dt:0.25:400 rate_two:1.0:100; do
    name=${r%%:*}; rest=${r#*:}; pdt=${rest%%:*}; np=${rest#*:}
    n=$(passes $name)
    check "run $name made $np spotting passes ($n)" "$([ "$n" = "$np" ] && echo 1 || echo 0)"
    L=$(total $name front_length)
    got=$(total $name launched)
    exp=$(awk -v l="$L" -v p="$pdt" -v r="$RATE" 'BEGIN { printf "%.6g", r * l * p }')
    tol=$(awk -v e="$exp" 'BEGIN { printf "%.6g", 4 * sqrt(e) + 0.05 * e }')
    check "run $name launched $got brands; rate x fireline length x time = $exp (tolerance $tol)" \
          "$(awk -v e="$exp" 'BEGIN { print (e > 100) ? 1 : 0 }' | grep -q 1 && near "$got" "$exp" "$tol" || echo 0)"
done
L1=$(grep '^\[FIRE SPOTTING\] launch_cells=' spot_rate.log | head -1 | sed -n 's/.* front_length=\([^ ]*\).*/\1/p')
L2=$(grep '^\[FIRE SPOTTING\] launch_cells=' spot_rate_dt.log | head -1 | sed -n 's/.* front_length=\([^ ]*\).*/\1/p')
check "the first pass sees the same fireline whatever the step ($L1 m and $L2 m, between 500 and 700 m)" \
      "$(awk -v a="$L1" -v b="$L2" 'BEGIN { print (a == b && a > 500 && a < 700) ? 1 : 0 }')"

# 2. P_base: twice the passes, twice the brands
a=$(total pbase launched); b=$(total pbase_dt launched)
tol=$(awk -v a="$a" 'BEGIN { printf "%.6g", 4 * sqrt(6 * a) }')
check "with P_base the run with half the step launches twice the brands ($b against 2 x $a, tolerance $tol)" \
      "$(awk -v a="$a" 'BEGIN { print (a > 100) ? 1 : 0 }' | grep -q 1 && near "$b" "$(awk -v a="$a" 'BEGIN { print 2 * a }')" "$tol" || echo 0)"

# 3. a spot radius below the cell: the landing cell burns
acc=$(total small accepted)
cells=$(awk -F, 'NR > 1 { s += $10 } END { print s + 0 }' spot_small.csv 2>/dev/null)
check "spot_radius = 5 m on 25 m cells: $acc landings accepted and $cells cells were flagged (at least half, and at least 20 landings)" \
      "$(awk -v i="$acc" -v c="$cells" 'BEGIN { print (i >= 20 && c >= 0.5 * i) ? 1 : 0 }')"

if [ $status -eq 0 ]; then echo "ALL PASS"; else echo "SOME CHECKS FAILED"; fi
exit $status
