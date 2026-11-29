#!/usr/bin/env python3
"""Computer-assisted proof of prop:counterexample (p = 221688), part 1: exhaustive table.

For every unit r modulo p = 221688 this evaluates Phi(p, r) exactly by the quadratic form along
Euclid's algorithm (thm:closed-form) and the canonical digit sum S(p, r) of r/p, writes the
complete table, and reports the minimizers of Phi and of S. The table is regenerated
deterministically on every run (about 2 MB), so it is not stored in the repository.
"""
import hashlib
import os
import sys
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import ROOT, write_json, write_text_atomic
from semigroup_mass.twogen import quadratic_form, cf_digits

P = 221688
TABLE = os.path.join("certificates", "minimizer_221688_units.csv")


def main():
    rows = []
    for r in range(1, P):
        if gcd(P, r) == 1:
            rows.append((r, quadratic_form(P, r)[0], sum(cf_digits(P, r))))
    text = "r,Phi,S\n" + "".join("%d,%d,%d\n" % row for row in rows)
    write_text_atomic(os.path.join(ROOT, "outputs", TABLE), text)
    m = min(row[1] for row in rows)
    s = min(row[2] for row in rows)
    best_at_s = min(row[1] for row in rows if row[2] == s)
    summary = {
        "p": P,
        "units": len(rows),
        "method": "quadratic form along Euclid's algorithm (thm:closed-form), every unit",
        "m(p)": m,
        "Phi minimizers": [row[0] for row in rows if row[1] == m],
        "digit sums of the Phi minimizers": sorted({row[2] for row in rows if row[1] == m}),
        "s(p)": s,
        "S minimizers": [row[0] for row in rows if row[2] == s],
        "Phi at the S minimizers": sorted({row[1] for row in rows if row[2] == s}),
        "least Phi at digit sum s(p)": best_at_s,
        "difference": best_at_s - m,
        "table": TABLE,
        "table_sha256": hashlib.sha256(text.encode("ascii")).hexdigest(),
    }
    write_json(os.path.join("certificates", "minimizer_221688_table.json"), summary)
    print("minimizer_221688 table               written (%d units)" % len(rows))


if __name__ == "__main__":
    main()
