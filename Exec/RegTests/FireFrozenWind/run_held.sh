#!/bin/bash
# FireFrozenWind with the atmosphere held (erf.advance_atmosphere = false): the
# fire reads the frozen GUST wind, so it must not depend on whether ERF advances
# the atmosphere.
#
#   [MPIRUN="mpirun -np 2"] [FCOMPARE=/path/to/amrex_fcompare] ./run_held.sh /path/to/erf_exec
#
# 1. inputs_plt (the atmosphere advances) to step 20; plt_fire_00020 is kept as
#    advancing_00020.
# 2. inputs_held to step 20 with a checkpoint at step 10 and the atmosphere's
#    plotfiles (plt_1_) at steps 0 and 20; plt_fire_00020 is kept as held_00020.
# 3. The fire of the two runs must be equal bit for bit: reference wind,
#    sampling height, level set and arrival time (compare_restart.py).
# 4. The held run must say that it holds the atmosphere and must end step 20 at
#    t = 10 s with the step of the inputs. With FCOMPARE set, its atmosphere at
#    step 20 must equal the one at step 0 exactly; a FCOMPARE that cannot be
#    run fails the test.
# 5. The held run restarted from chk00010 must give the same fire at step 20,
#    end at t = 10 s with the same step, and leave the atmosphere unchanged.

set -u
EXE=${1:?usage: run_held.sh /path/to/erf_exec}
FIRE_FIELDS="fire_wind_ref_u fire_wind_ref_v fire_extract_z fire_phi fire_arrival_time"
ATM_VARS="density rhotheta x_velocity y_velocity z_velocity pressure"
rm -rf chk000* plt_fire_* plt_1_* advancing_00020 held_00020 held_start Backtrace.*
status=0

# same_atmosphere A B pass-text fail-text: the two plotfiles of the atmosphere
# must be equal. Skipped only when FCOMPARE is not set; a path that cannot be
# run fails.
same_atmosphere () {
    if [ -z "${FCOMPARE:-}" ]; then
        echo "state    SKIP  FCOMPARE is not set: the atmosphere's plotfiles are not compared"
        return
    fi
    if [ ! -x "$FCOMPARE" ]; then
        echo "state    FAIL  FCOMPARE = $FCOMPARE cannot be run"
        status=1
        return
    fi
    if [ -d "$1" ] && [ -d "$2" ] && "$FCOMPARE" "$1" "$2" > fcompare_held.log 2>&1 \
        && grep -q 'PLOTFILE AGREE' fcompare_held.log; then
        echo "state    PASS  $3"
    else
        echo "state    FAIL  $4"; tail -n 20 fcompare_held.log
        status=1
    fi
}

${MPIRUN:-} "$EXE" inputs_plt max_step=20 > run_advancing.log 2>&1 \
    || { echo "advancing run failed"; tail -n 30 run_advancing.log; exit 1; }
[ -d plt_fire_00020 ] || { echo "no plt_fire_00020 from the advancing run"; exit 1; }
mv plt_fire_00020 advancing_00020

${MPIRUN:-} "$EXE" inputs_held max_step=20 erf.check_int=10 erf.plot_int_1=20 \
    "erf.plot_vars_1=$ATM_VARS" > run_held.log 2>&1 \
    || { echo "held run failed"; tail -n 30 run_held.log; exit 1; }
[ -d plt_fire_00020 ] || { echo "no plt_fire_00020 from the held run"; exit 1; }
[ -d chk00010 ] || { echo "no checkpoint chk00010"; exit 1; }
mv plt_fire_00020 held_00020
[ -d plt_1_00000 ] || { echo "no plt_1_00000 from the held run"; exit 1; }
mv plt_1_00000 held_start

echo "held fire against the fire of the advancing atmosphere"
# shellcheck disable=SC2086
${PYTHON:-python3} compare_restart.py advancing_00020 held_00020 $FIRE_FIELDS || status=1

if grep -q 'erf.advance_atmosphere = false: the state of the atmosphere is held' run_held.log; then
    echo "held     PASS  the run reports that the atmosphere is held"
else
    echo "held     FAIL  the run does not report that the atmosphere is held"
    status=1
fi
if grep -q 'Coarse STEP 20 ends. TIME = 10 DT = 0.5$' run_held.log; then
    echo "time     PASS  step 20 ends at t = 10 s with dt = 0.5 s"
else
    echo "time     FAIL  step 20 does not end at t = 10 s with dt = 0.5 s"
    status=1
fi
same_atmosphere held_start plt_1_00020 "the atmosphere at step 20 equals the one at step 0" \
    "the atmosphere changed in the held run"

rm -rf plt_1_00020
${MPIRUN:-} "$EXE" inputs_held max_step=20 erf.restart=chk00010 erf.plot_int_1=20 \
    "erf.plot_vars_1=$ATM_VARS" > run_held_restart.log 2>&1 \
    || { echo "held restart failed"; tail -n 30 run_held_restart.log; exit 1; }
[ -d plt_fire_00020 ] || { echo "no plt_fire_00020 from the held restart"; exit 1; }
echo "held restart against the straight held run"
# shellcheck disable=SC2086
${PYTHON:-python3} compare_restart.py held_00020 plt_fire_00020 $FIRE_FIELDS || status=1
if grep -q 'Restart from native checkpoint chk00010' run_held_restart.log \
    && grep -q 'erf.advance_atmosphere = false: the state of the atmosphere is held' run_held_restart.log \
    && ! grep -q '^Coarse STEP 10 ends' run_held_restart.log; then
    echo "restart  PASS  the run restarted from chk00010 with the atmosphere held"
else
    echo "restart  FAIL  the run did not restart from chk00010 with the atmosphere held"
    status=1
fi
if grep -q 'Coarse STEP 20 ends. TIME = 10 DT = 0.5$' run_held_restart.log; then
    echo "time     PASS  the restart ends step 20 at t = 10 s with dt = 0.5 s"
else
    echo "time     FAIL  the restart does not end step 20 at t = 10 s with dt = 0.5 s"
    status=1
fi
same_atmosphere held_start plt_1_00020 "the atmosphere after the held restart equals the one at step 0" \
    "the atmosphere changed in the held restart"
rm -rf chk000* plt_1_* held_start
exit $status
