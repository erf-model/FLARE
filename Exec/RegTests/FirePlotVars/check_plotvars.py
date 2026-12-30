#!/usr/bin/env python3
"""Compare a fire plotfile written with erf.fire.plot_vars with the full one.

    python3 check_plotvars.py FULL_PLOTFILE SELECTED_PLOTFILE NAME [NAME ...]

The selected plotfile must hold exactly the named fields, in the order given,
and every value must equal the full plotfile's field of the same name. Its
FireMetadata.json must give the same number of fields. The full plotfile must
hold more fields than the selection (otherwise the comparison shows nothing),
and the named fields must not all be equal to each other in it (a selection
that copied the wrong slot would then go unseen).
"""
import json, os, sys
import erf_plotfile as ep


def flat(a):
    return [v for plane in a for row in plane for v in row]


def main():
    full, sel, names = sys.argv[1], sys.argv[2], sys.argv[3:]
    fail = 0

    def check(ok, what):
        nonlocal fail
        print(("PASS  " if ok else "FAIL  ") + what)
        fail += 0 if ok else 1

    hf, df = ep.read_fields(full, names)
    hs = ep._read_header(sel)
    check(len(hf["names"]) > len(names), "the full plotfile holds more fields (%d) than the selection (%d)" % (len(hf["names"]), len(names)))
    # the default content of this deck: 20 base fields and the two live-fuel moistures
    check(len(hf["names"]) == 22 and hf["names"][0] == "fire_phi" and hf["names"][-2:] == ["fire_fuel_mc_lh", "fire_fuel_mc_lw"],
          "the full plotfile holds 22 fields, fire_phi first and the live-fuel moistures last (%d, %s ... %s)"
          % (len(hf["names"]), hf["names"][0], hf["names"][-1]))
    check(hs["names"] == names, "the selected plotfile holds %s (wanted %s)" % (hs["names"], names))
    with open(os.path.join(sel, "FireMetadata.json")) as fh:
        meta = json.load(fh)
    check(meta["n_variables"] == len(names), "FireMetadata.json gives %d fields" % meta["n_variables"])
    if hs["names"] == names:
        _, ds = ep.read_fields(sel, names)
        for n in names:
            a, b = flat(df[n]), flat(ds[n])
            check(a == b, "%s equals the full plotfile's in all %d cells" % (n, len(a)))
        distinct = all(flat(df[names[0]]) != flat(df[n]) for n in names[1:])
        check(distinct, "the named fields differ from each other in the full plotfile")
    burned = sum(1 for v in flat(df["fire_phi"]) if v < 0.0) if "fire_phi" in names else -1
    if burned >= 0:
        check(burned > 0, "the fire has burned cells (%d), so the fields are not constants" % burned)
    print("ALL PASS" if fail == 0 else "%d FAILED" % fail)
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
