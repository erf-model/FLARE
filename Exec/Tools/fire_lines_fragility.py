#!/usr/bin/env python3
"""Illustrative fire-exposure fragility from the demo runs, plus the numbers for the deck.

    fire_lines_fragility.py <figs_dir> <case>=<run_dir> [<case>=<run_dir> ...]

Inputs per case (from fire_lines_plot.py): <figs>/<case>_spans.csv, <case>_towers.csv; <run_dir>/fire_stats.csv,
ignitions_spinup.csv and lines_meta.json. Stops when a line of lines_meta.json has no spans (or no towers, with frames)
there, or a value is not finite.
IM: peak fire radiation reaching the item (kW/m^2): on the span's most exposed node, on the tower's most exposed member.
Damage flags: each wire and tower against its own line's limits in lines_meta.json (wire_limit_C, steel_limit_C;
fire_lines_limits.py). Defaults: wire T > 100 C (chosen), tower steel T > 400 C (EN 1993-1-2 Table 3.1: k_y < 1
above 400 C). Wires, and towers, with different limits are fitted and coloured apart, one group per limit: a curve
through both would lie between them and be too wide.
Types: a line of lines_meta.json may name its wire (wire_type) and its towers (tower_type). Wires, and towers, are
then fitted one group per type and limit: lines with the same name and the same limit share a curve, whatever
their case. When one line with wires (or towers) is named, every such line of every case must be: the tool stops
otherwise, since a line without a name belongs to no type. Names are compared as written.
Fit: lognormal CDF by maximum likelihood (Baker 2015), with fit() of Structures/Tools/fragility_fit. An item that no
fire radiation reached and that is not flagged is left out: a lognormal curve is 0 there, whatever its median. No curve
is given when the data have no best one: nothing or everything flagged, flagged and unflagged items separated in
exposure (only a range for the median is known), or flags that do not become more frequent with exposure. When
no group has a curve, the figure shows peak temperature against exposure with the flags instead.
Writes fragility_fire.png and
summary.json (per case: burned_ha [ha], head_ros_median_ms [m/s, median of fire_stats head_ros_ms from 15 min after
ignition on; a front speed, not the head distance over time], fire_min [min], peak_cond_T and peak_steel_T [C],
spans_burned, spans_total, peak_flux_kW [kW/m^2]; head_km is added by fire_head_distance.py; pool: n, fits, no_fit, flagged,
limits_C when a line has a limit other than the default, and, when a line has a type name, types and counts (per
key of fits: n items, of which flagged; a curve from about 10 items or fewer is weakly determined). A key of fits is
wire or tower, followed by the type when the lines are named and by the limit when there are several, as in
"wire 200 C" or "wire ACSR/Drake 200 C"; no_fit gives the reason for each group whose fit is null, and
the range of the median, median_above_kW and median_below_kW, where the data give one).
"""
import csv, json, math, os, sys
import numpy as np
from scipy.stats import norm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))     # also under python -I
import fire_lines_limits, fire_lines_run

if len(sys.argv) < 3 or any("=" not in arg for arg in sys.argv[2:]):
    sys.exit(__doc__.split("\n\n")[1])
FIG = sys.argv[1]
RUNS = dict(arg.split("=", 1) for arg in sys.argv[2:])
cases = list(RUNS)
if len(cases) != len(sys.argv) - 2 or "pool" in cases:
    sys.exit("each case needs a name of its own, other than pool")
F = lambda c: c * 9.0 / 5.0 + 32.0       # the limits are in deg C; the margin plot shows deg F
summ, items = {}, []


def table(name, columns):
    """The rows of a csv file in the figure directory, with these columns as finite numbers."""
    fn = os.path.join(FIG, name)
    try:
        with open(fn, encoding="utf-8") as f:
            rows = list(csv.DictReader(f)); f.seek(0); head = f.readline().strip().split(",")
    except OSError as e:
        raise ValueError(f"{fn}: {e.strerror or e}; run fire_lines_plot.py first") from e
    if not set(columns) <= set(head):
        raise ValueError(f"{fn}: no column {', '.join(sorted(set(columns) - set(head)))}; run fire_lines_plot.py again")
    if name.endswith("_spans.csv") and "closest_burn_m" not in head:           # inf when nothing burned
        raise ValueError(f"{fn}: no column closest_burn_m; run fire_lines_plot.py again")
    for r in rows:
        for k in columns:
            try:
                r[k] = float(r[k])
            except (TypeError, ValueError):
                r[k] = math.nan
            if not math.isfinite(r[k]):
                raise ValueError(f"{fn}: line {r['line']}: {k} is not a finite number")
    return rows


limits = {"wire": {}, "tower": {}}         # of the lines with items of that kind, by (case, line)
for c in cases:
    try:
        sp, tw = (table(f"{c}_{what}.csv", cols) for what, cols in (
            ("spans", ("span", "peak_T_C", "peak_fire_flux_W_m2", "fire_dx_m")), ("towers", ("tower", "peak_steel_T_C", "peak_fire_flux_W_m2"))))
        fs = fire_lines_run.fire_stats(RUNS[c], ("burned_area_ha", "head_ros_ms"))
        t_ign = fire_lines_run.after_ignition(RUNS[c], fs["time_s"][-1])
        fn = os.path.join(RUNS[c], "lines_meta.json")
        meta, lim = fire_lines_limits.load(fn)
    except ValueError as e:
        sys.exit(str(e))
    # head speed: burned-area-weighted is noisy; report the median of head_ros from 15 min after ignition on
    late = fs["time_s"] >= t_ign + 900
    head = float(np.median(fs["head_ros_ms"][late])) if late.any() else None
    for what, rows, want in (("spans", sp, set(lim)), ("towers", tw, {m["name"] for m in meta if m.get("frames")})):
        have = {r["line"] for r in rows}
        if have - set(lim):
            sys.exit(f"{fn}: no line named {', '.join(sorted(have - set(lim)))}, which {c}_{what}.csv has")
        if want - have:
            sys.exit(f"{c}_{what}.csv: no {what} of line {', '.join(sorted(want - have))}, which {fn} has")
    for r in sp:
        items.append(("wire", c, r["peak_fire_flux_W_m2"] / 1000.0, r["peak_T_C"] > lim[r["line"]]["wire_limit_C"], r["peak_T_C"], r["line"]))
        limits["wire"][c, r["line"]] = lim[r["line"]]
    for r in tw:
        ln = r["line"]
        items.append(("tower", c, r["peak_fire_flux_W_m2"] / 1000.0, r["peak_steel_T_C"] > lim[ln]["steel_limit_C"], r["peak_steel_T_C"], ln))
        limits["tower"][c, ln] = lim[ln]
    # a span counts as reached when burned cells lie within one fire cell of it
    dx_burn = sp[0]["fire_dx_m"]
    summ[c] = dict(burned_ha=float(fs["burned_area_ha"][-1]), head_ros_median_ms=head,
                   fire_min=round((float(fs["time_s"][-1]) - t_ign) / 60.0),
                   peak_cond_T=max(r["peak_T_C"] for r in sp),
                   peak_steel_T=max((r["peak_steel_T_C"] for r in tw), default=None),
                   spans_burned=sum(float(r["closest_burn_m"]) <= dx_burn for r in sp), spans_total=len(sp),
                   peak_flux_kW=max(r["peak_fire_flux_W_m2"] for r in sp) / 1000.0)


# one group per kind, type and distinct limit: (kind, limit, name in the fits, its lines when the kind has several
# limits, colour, items, type or None)
LIMIT_KEY = {"wire": "wire_limit_C", "tower": "steel_limit_C"}
TYPE_KEY = {"wire": "wire_type", "tower": "tower_type"}
COLOURS = {"wire": ("#c0392b", "#e67e22", "#8e44ad", "#7f8c8d"), "tower": ("#2f6b55", "#2980b9", "#7d8c1f", "#7f8c8d")}
groups = []
for kind, key in LIMIT_KEY.items():
    named = {cl: lim[TYPE_KEY[kind]] for cl, lim in limits[kind].items()}
    bare = sorted(f"{c} {ln}" for (c, ln), t in named.items() if t is None)
    if bare and len(bare) < len(named):
        sys.exit(f"{TYPE_KEY[kind]}: no name for line(s) {', '.join(bare)} (case and line), and another line has one; "
                 f"name every line with {kind}s in its case's lines_meta.json (and lines_config.json), or none")
    several = len(fire_lines_limits.distinct(limits[kind], key)) > 1
    n = 0
    for t in sorted(set(named.values()), key=lambda t: t or ""):
        of_type = {cl: lim for cl, lim in limits[kind].items() if named[cl] == t}
        for v, lines in fire_lines_limits.distinct(of_type, key):
            groups.append((kind, v, " ".join([kind] + [t] * (t is not None) + [f"{v:g} C"] * several),
                           [f"{c.capitalize()} {ln}" for c, ln in lines] * several,
                           COLOURS[kind][n % 4], [i for i in items if i[0] == kind and (i[1], i[5]) in lines], t))
            n += 1
pool = dict(n=len(items))
if any(v != fire_lines_limits.KEYS[LIMIT_KEY[kind]][0] for kind, v, *_ in groups):
    pool["limits_C"] = {kind: {f"{c} {ln}": lim[LIMIT_KEY[kind]] for (c, ln), lim in limits[kind].items()} for kind in limits}
if any(g[6] is not None for g in groups):
    pool["types"] = {kind: {f"{c} {ln}": lim[TYPE_KEY[kind]] for (c, ln), lim in limits[kind].items()} for kind in limits}
if len({g[2] for g in groups}) < len(groups):       # limits that differ after the sixth digit
    sys.exit("two limits of one kind and type are written alike, as in " + ", ".join(sorted(g[2] for g in groups))
             + "; give limits that differ in their first six digits")
if "types" in pool:
    pool["counts"] = {name: dict(n=len(sel), flagged=int(sum(i[3] for i in sel))) for _, _, name, _, _, sel, _ in groups}
both = {name: fire_lines_run.fit([i[2] for i in sel], [i[3] for i in sel]) for _, _, name, _, _, sel, _ in groups}
fits = {name: f for name, (f, _) in both.items()}
no_fit = {name: why for name, (_, why) in both.items() if why}
flagged = {k: int(sum(i[3] for i in items if i[0] == k)) for k in ("wire", "tower")}
MARKERS = "os^Dv<>p*hXPd"


def median_range(why):
    """The range of the median in words, or nothing."""
    lo, hi = why.get("median_above_kW"), why.get("median_below_kW")
    return "" if lo is None or hi is None else f"median between {lo:.3g} and {hi:.3g} kW/m²"


def finish(fig):
    fig.savefig(os.path.join(FIG, "fragility_fire.png"), dpi=170, bbox_inches="tight")
    summ["pool"] = dict(pool, fits=fits, no_fit=no_fit, flagged=flagged)
    text = json.dumps(summ, indent=1, allow_nan=False)
    with open(os.path.join(FIG, "summary.json"), "w") as f:
        f.write(text)
    print(text)


if not any(fits.values()):
    # no curve can be fitted: show how close each item came instead
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.95), sharex=True)
    for ax, kind in zip(axs, LIMIT_KEY):
        default = fire_lines_limits.KEYS[LIMIT_KEY[kind]][0]
        own = [g for g in groups if g[0] == kind] or [(kind, default, kind, "", "k", [], None)]
        several = len({g[1] for g in own}) > 1        # limits; several types can share one
        top = F(max(g[1] for g in own))
        for _, v, _, names, col, its, t in own:
            for n, c in enumerate(cases):
                mk = MARKERS[n % len(MARKERS)]
                sel = [i for i in its if i[1] == c]
                if sel:
                    ax.semilogx([max(i[2], 0.1) for i in sel], [F(i[4]) for i in sel], mk, ms=4.5, color=col, alpha=0.7,
                                mfc=col if mk == "o" else "none",
                                label=f"{c.capitalize()}{f' {t}' if t is not None else ''} ({len(sel)}{f', limit {F(v):.0f} °F' if several else ''})")
        for v in sorted({g[1] for g in own}):          # one flag per limit, named for every group that has it
            share = [g for g in own if g[1] == v]
            col, names = share[0][4] if len(share) == 1 else "k", f" ({', '.join(ln for g in share for ln in g[3])})"
            lab = "steel flag (EN 1993-1-2)" if kind == "tower" and v == default else f"{'steel' if kind == 'tower' else 'wire'} flag (chosen)"
            ax.axhline(F(v), color=col if several else "k", ls="--", lw=1.2)
            if several:      # each limit in the colour of its items, named just above its line
                ax.text(350, F(v), f"{lab}{names}: {F(v):.0f} °F", fontsize=7, va="bottom", ha="right", color=col)
            else:
                ax.text(0.12, F(v) * 0.93, f"{lab}: {F(v):.0f} °F", fontsize=7, va="top")
        top = max([top] + [F(i[4]) for g in own for i in g[5]])      # no item outside the axes
        ax.set_ylim(0, top * 1.08); ax.grid(alpha=0.3, which="both")
        # one flag leaves room beside the points; with several the legend would cover a flag's label
        ax.legend(fontsize=7, **(dict(loc="upper center", bbox_to_anchor=(0.5, -0.17)) if len(own) > 1 else dict(loc="center left")))
        ax.set_xlabel("peak fire radiation reaching it [kW/m²]")
        ax.set_title({"wire": "Wires: peak temperature", "tower": "Tower steel: peak temperature"}[kind], fontsize=9)
    axs[0].set_ylabel("°F"); axs[0].set_xlim(0.08, 400)
    ranges = [f"{name}: {median_range(why)}" for name, why in no_fit.items() if median_range(why)]
    fig.tight_layout()
    fig.text(0.01, 0.0, "\n".join(["Items that received less than 0.1 kW/m² are drawn at 0.1 kW/m²."] + ranges), fontsize=6.5, color="0.4", va="top")
    finish(fig); sys.exit(0)
fig, ax = plt.subplots(figsize=(6.6, 3.95))
for kind, v, name, lines, col, sel, t in groups:
    x = np.array([max(i[2], 0.1) for i in sel]); y = np.array([i[3] for i in sel])
    jit = (np.random.default_rng(1).random(len(y)) - 0.5) * 0.04
    what = f"{kind}s{f' {t}' if t is not None else ''}{f' above {F(v):.0f} °F (' + ', '.join(lines) + ')' if lines else ''}"
    ax.semilogx(x, y + jit, "o", ms=4, color=col, alpha=0.6, label=f"{what}: {y.sum()} of {len(y)} flagged")
    f = fits[name]
    if not f:
        ax.plot([], [], " ", label=f"no fit ({median_range(no_fit[name]) or 'see summary.json'})")
    else:
        xx = np.logspace(np.log10(x.min() / 2), np.log10(x.max() * 2), 200)
        ax.semilogx(xx, norm.cdf(np.log(xx / f["median_kW"]) / f["beta"]), "-", color=col, lw=2,
                    label=f"fit: median {f['median_kW']:.1f} kW/m², dispersion {f['beta']:.2f}")
ax.set_xlabel("peak fire radiation reaching the span or tower [kW/m²]")
ax.set_ylabel("chance of passing the flag")
ax.set_ylim(-0.08, 1.08); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7.5, loc="center right")
ax.set_title("Illustrative fire fragility, " + " and ".join(c.capitalize() for c in cases) + " runs pooled", fontsize=9.5)
fig.tight_layout()
fig.text(0.01, 0.0, "Items that received less than 0.1 kW/m² are drawn at 0.1 kW/m².", fontsize=6.5, color="0.4", va="top")
finish(fig)
