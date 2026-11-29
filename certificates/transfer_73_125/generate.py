#!/usr/bin/env python3
"""How the positive vector of the transfer certificate (thm:typical-upper, app:typical) was found.

This script is provenance, not part of the proof and not run by run_all.sh. It builds the same
65536-state matrix as verify.py, with each edge weight exp(f_upper) evaluated in floating point
from the exact rational exponent that verify.py uses, runs power iteration for the dominant right
eigenvector, scales it so that its least entry is about 2.8 * 10^10, and rounds every entry up to
an integer. It writes the vector to the file given by --out (never over the committed vector) and
prints the largest floating-point row ratio (T h)_w / h_w.

Floating-point exponentials may differ in the last bit between platforms, so a regenerated vector
need not be byte-identical to positive_vector.json. That does not matter for the proof: verify.py
certifies whatever integer vector certificate.json names, in exact arithmetic. To certify a
regenerated vector, put it at positive_vector.json, set vector_sha256 in certificate.json to its
SHA-256, and run verify.py.

Usage: python3 certificates/transfer_73_125/generate.py --out /tmp/vector.json [--iterations 400]
"""
import argparse
import json
import math
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from verify import cost, digits, log_lower, tail_min, load  # same matrix as the verifier


def build(spec):
    M, n = spec["alphabet"], spec["context"]
    s, t, c = (F(*spec[k]) for k in ("s", "t", "c"))
    beta = s + t * c
    N = M ** (2 * n)
    future = [tail_min(digits(j, M, n)) for j in range(M ** n)]
    past = [tail_min(list(reversed(digits(j, M, n)))) for j in range(M ** n)]
    logs = {(a, j): log_lower(a + past[j]) for a in range(1, M + 1) for j in range(M ** n)}
    rows = []
    for state in range(N):
        past_label = state // M ** n
        a = (state // M ** (n - 1)) % M + 1
        u = past[past_label]
        future_prefix = state % M ** (n - 1)
        next_prefix = state % M ** (2 * n - 1)
        row = []
        for appended in range(M):
            xi = future[future_prefix * M + appended]
            f_upper = t * cost(a, xi, u) - beta * logs[(a, past_label)]
            row.append((next_prefix * M + appended, math.exp(float(f_upper))))
        rows.append(row)
    return rows


def apply(rows, h):
    return [sum(w * h[j] for (j, w) in row) for row in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", required=True, help="where to write the integer vector (JSON list)")
    parser.add_argument("--iterations", type=int, default=400)
    args = parser.parse_args()
    target = os.path.abspath(args.out)
    if target == os.path.join(HERE, "positive_vector.json"):
        sys.exit("refusing to overwrite the committed vector; choose another --out")
    spec, _ = load()
    rows = build(spec)
    h = [1.0] * len(rows)
    for _ in range(args.iterations):
        g = apply(rows, h)
        top = max(g)
        h = [v / top for v in g]
    least = min(h)
    vec = [int(math.ceil(v / least * 2.8e10)) for v in h]
    g = apply(rows, vec)
    ratio = max(g[i] / vec[i] for i in range(len(vec)))
    with open(target, "w", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps(vec) + "\n")
    print("wrote %d entries to %s; largest floating-point row ratio %.8f" % (len(vec), target, ratio))


if __name__ == "__main__":
    main()
