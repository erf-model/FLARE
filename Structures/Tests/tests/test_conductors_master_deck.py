#!/usr/bin/env python3
"""Check the input lines of Structures/Exec/inputs_conductors_master_reference for a comment that runs into the value.

AMReX's ParmParse starts a comment at a '#' only after white space: in "0.0635# text" the value is "0.0635#". Every line
that sets an input, commented out or not ("#key = value"; "#" and a blank start prose), must have a value, and white space
before its comment. Nothing else about the values is checked.
"""
import os
import re
import sys

DECK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Exec", "inputs_conductors_master_reference")


def problem(line):
    """What is wrong with a line that sets an input, or None."""
    m = re.match(r"#?([A-Za-z_]\w*(?:\.[\w<>]+)+)\s*=(.*)", line)
    if not m:
        return None
    value = m.group(2)
    bare = re.sub(r'"[^"]*"', "quoted", value)
    if re.search(r"[^\s#]#", bare):
        return "no white space before the comment of " + m.group(1)
    if not bare.split("#")[0].strip():
        return m.group(1) + " has no value"
    return None


def main():
    # the check itself: each of these must be found, or passed
    for line, wrong in (("#a.b = 1 2# text", True), ("a.b = 1# text", True), ("#a.b =   # text", True), ("#a.b = 1 2 # text", False),
                        ('a.b = "x#1" # text', False), ("#   text with a.b = in it", False)):
        if (problem(line) is not None) != wrong:
            print("FAIL: the check misreads '%s'" % line)
            return 1
    with open(DECK, encoding="utf-8") as f:
        lines = f.read().splitlines()
    bad = ["line %d: %s" % (i, p) for i, p in enumerate(map(problem, lines), 1) if p]
    inputs = sum(1 for l in lines if re.match(r"#?[A-Za-z_]\w*(?:\.[\w<>]+)+\s*=", l))
    print("%d input lines in %s" % (inputs, os.path.normpath(DECK)))
    if inputs < 100:
        bad.append("only %d input lines found" % inputs)
    for b in bad:
        print("FAIL: " + b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
