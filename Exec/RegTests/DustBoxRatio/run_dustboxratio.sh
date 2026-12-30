#!/bin/sh
# DustBoxRatio: atmosphere boxes whose x,y lengths the dust grid ratio does not
# divide. For erf.dust.grid_ratio = 4 and 5 the deck runs twice:
#
#   one    one rank, one 20 x 20 box
#   split  MPIRUN (two ranks), amr.max_grid_size_x/_y = 8: nine boxes of 7, 7 and
#          6 cells a side, which neither 4 nor 5 divides
#
# and the two runs must give the same dust plotfile and the same dust CSV files.
# The split run is then restarted from its step-20 checkpoint and must end with
# the same dust plotfile.
# Until 2026-12 the split run stopped at start-up ("Box sizes not divisible by
# grid_ratio").
#
#   [MPIRUN="mpirun -np 2"] sh run_dustboxratio.sh /path/to/flare [extra args...]

set -u
EXE=${1:?usage: run_dustboxratio.sh /path/to/flare [extra args]}
shift || true
PY=${PYTHON:-python3}

# FCOMPARE comes from CTest; the submodule tool is the fallback for a hand run
FCOMPARE=${FCOMPARE:-$(dirname "$EXE")/Submodules/ERF/Submodules/AMReX/Tools/Plotfile/amrex_fcompare}
if [ ! -x "$FCOMPARE" ]; then
    echo "  dust box ratio: amrex_fcompare not found (set FCOMPARE): FAIL"; exit 1
fi

ok=yes
common="amrex.call_addr2line=0"
for C in 4 5; do
    one=one_$C; split=split_$C
    rm -rf $one $split
    mkdir -p $one $split
    for f in inputs input_sounding dust_suppression.asc dust_blast_schedule.csv dust_road_schedule.csv; do
        cp "$f" $one/; cp "$f" $split/
    done
    ( cd $one && "$EXE" inputs $common erf.dust.grid_ratio=$C "$@" > run.log 2>&1 ) \
        || { echo "  ratio $C: the one-box run failed: FAIL"; tail -20 $one/run.log; exit 1; }
    ( cd $split && ${MPIRUN:-mpirun -np 2} "$EXE" inputs $common erf.dust.grid_ratio=$C \
          amr.max_grid_size_x=8 amr.max_grid_size_y=8 erf.check_int=20 erf.check_file=chk "$@" > run.log 2>&1 ) \
        || { echo "  ratio $C: the split run failed: FAIL"; tail -20 $split/run.log; ok=no; continue; }

    # 1. the split run really has boxes the ratio does not divide
    if $PY - $one/plt_dust_00040/Level_0/Cell_H $split/plt_dust_00040/Level_0/Cell_H $C <<'EOF'
import re, sys
def boxes(p):
    out = []
    for l in open(p):
        m = re.match(r"\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\)", l)
        if m:
            v = [int(x) for x in m.groups()]
            out.append((v[3] - v[0] + 1, v[4] - v[1] + 1))
    return out
C = int(sys.argv[3])
one, split = boxes(sys.argv[1]), boxes(sys.argv[2])
# dust boxes are the atmosphere boxes refined by C
atm = sorted(set(n // C for b in split for n in b))
bad = [n for n in atm if n % C != 0]
good = (len(one) == 1 and len(split) == 9 and atm == [6, 7] and len(bad) == 2
        and all(n % C == 0 for b in split for n in b))
print(f"  ratio {C}: boxes one={len(one)} split={len(split)}, atmosphere box lengths {atm}, "
      f"not divisible by {C}: {bad}: " + ("PASS" if good else "FAIL"))
sys.exit(0 if good else 1)
EOF
    then :; else ok=no; fi

    # 2. the dust plotfiles agree in every field
    if "$FCOMPARE" -a -r 1.0e-12 --abs_tol 1.0e-16 $one/plt_dust_00040 $split/plt_dust_00040 > fcompare_$C.log 2>&1; then
        echo "  ratio $C: dust plotfile at step 40 agrees to 1e-12: PASS"
    else
        echo "  ratio $C: dust plotfile at step 40 differs: FAIL"; tail -40 fcompare_$C.log; ok=no
    fi

    # 3. the dust fields are not trivial: emission varies over the grid and dust has been deposited
    if $PY check_dustboxratio.py fields $one/plt_dust_00040 $C; then :; else ok=no; fi

    # 4. every dust CSV agrees number by number
    if $PY check_dustboxratio.py csv $one $split $C; then :; else ok=no; fi

    # 5. a restart of the split run from its step-20 checkpoint ends with the dust
    #    plotfile of the uninterrupted split run
    rst=restart_$C
    rm -rf $rst; mkdir -p $rst
    for f in inputs input_sounding dust_suppression.asc dust_blast_schedule.csv dust_road_schedule.csv; do cp "$f" $rst/; done
    if [ -d $split/chk00020 ]; then
        cp -r $split/chk00020 $rst/
        if ( cd $rst && ${MPIRUN:-mpirun -np 2} "$EXE" inputs $common erf.dust.grid_ratio=$C \
                 amr.max_grid_size_x=8 amr.max_grid_size_y=8 erf.restart=chk00020 "$@" > run.log 2>&1 ) \
           && grep -q "chk00020" $rst/run.log \
           && "$FCOMPARE" -r 1.0e-14 --abs_tol 1.0e-18 $split/plt_dust_00040 $rst/plt_dust_00040 > fcompare_restart_$C.log 2>&1; then
            echo "  ratio $C: restart from step 20 on the split boxes gives the same dust plotfile at step 40: PASS"
        else
            echo "  ratio $C: restart from step 20 on the split boxes: FAIL"; tail -20 $rst/run.log; tail -20 fcompare_restart_$C.log 2>/dev/null; ok=no
        fi
    else
        echo "  ratio $C: the split run wrote no checkpoint at step 20: FAIL"; ok=no
    fi
done

[ "$ok" = yes ] && { echo "  dust box ratio: all checks passed"; exit 0; }
echo "  dust box ratio: FAILED"; exit 1
