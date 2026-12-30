#!/usr/bin/env python3
"""DustBoxRatio: checks used by run_dustboxratio.sh.

    python3 check_dustboxratio.py fields <dust plotfile> <ratio>
    python3 check_dustboxratio.py csv <one-box run dir> <split run dir> <ratio>

fields  The dust plotfile of the one-box run is on the refined grid (20 C cells a
        side) and is not trivial: the emission flux, the suppression coverage,
        the surface concentration and the deposition each take more than one
        value over the grid, and emission and deposition are positive
        somewhere. A comparison of two uniform or empty fields would pass for
        any box layout.
csv     Every CSV and .dat file the dust module wrote in the one-box run exists
        in the split run with the same rows, and every number agrees to 1e-12
        (relative). At least one file with numbers must be found.

Plotfiles are read with erf_plotfile.py (ERF Exec/Tools; CTest copies it beside
this script). No numpy.
"""
import glob
import os
import sys

RTOL = 1.0e-12


def fields(plotfile, ratio):
    import erf_plotfile as ep
    names = ["dust_emission_flux", "dust_suppression", "dust_conc_sfc", "dust_deposition_rate"]
    hdr, data = ep.read_fields(plotfile, names)
    lo, hi = hdr["domains"][0]
    nx, ny = hi[0] - lo[0] + 1, hi[1] - lo[1] + 1
    ok = True
    good = (nx == 20 * ratio and ny == 20 * ratio)
    print(f"  ratio {ratio}: dust grid {nx} x {ny} cells (20 x 20 atmosphere cells refined by {ratio}): "
          + ("PASS" if good else "FAIL"))
    ok = ok and good
    for name in names:
        vals = [data[name][i][j][0] for i in range(nx) for j in range(ny)]
        vmin, vmax = min(vals), max(vals)
        distinct = len(set(vals))
        good = distinct > 1 and vmin == vmin and vmax == vmax
        if name in ("dust_emission_flux", "dust_deposition_rate"):
            good = good and vmax > 0.0
        print(f"  ratio {ratio}: {name} from {vmin:.3e} to {vmax:.3e}, {distinct} distinct values: "
              + ("PASS" if good else "FAIL"))
        ok = ok and good
    return ok


def rows(path):
    out = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            out.append(s.replace(",", " ").split())
    return out


def csv(one, split, ratio):
    files = sorted(os.path.basename(p) for pat in ("*.csv", "*.dat") for p in glob.glob(os.path.join(one, pat)))
    inputs = {"dust_blast_schedule.csv", "dust_road_schedule.csv"}
    files = [f for f in files if f not in inputs]
    ok = True
    numbers = 0
    for f in files:
        other = os.path.join(split, f)
        if not os.path.exists(other):
            print(f"  ratio {ratio}: {f} is missing in the split run: FAIL")
            ok = False
            continue
        a, b = rows(os.path.join(one, f)), rows(other)
        if len(a) != len(b):
            print(f"  ratio {ratio}: {f} rows one={len(a)} split={len(b)}: FAIL")
            ok = False
            continue
        worst, count, same = 0.0, 0, True
        for ra, rb in zip(a, b):
            if len(ra) != len(rb):
                same = False
                break
            for x, y in zip(ra, rb):
                try:
                    fx, fy = float(x), float(y)
                except ValueError:
                    same = same and (x == y)
                    continue
                if fx != fx or fy != fy:
                    same = False
                    continue
                count += 1
                if fx != fy:
                    worst = max(worst, abs(fx - fy) / max(abs(fx), abs(fy)))
        good = same and worst <= RTOL
        numbers += count
        print(f"  ratio {ratio}: {f} {len(a)} rows, {count} numbers, worst relative difference {worst:.2e}: "
              + ("PASS" if good else "FAIL"))
        ok = ok and good
    good = numbers > 0
    print(f"  ratio {ratio}: {len(files)} dust files compared, {numbers} numbers: " + ("PASS" if good else "FAIL"))
    return ok and good


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "fields":
        return 0 if fields(sys.argv[2], int(sys.argv[3])) else 1
    if len(sys.argv) >= 5 and sys.argv[1] == "csv":
        return 0 if csv(sys.argv[2], sys.argv[3], int(sys.argv[4])) else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
