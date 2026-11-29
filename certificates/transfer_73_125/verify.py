#!/usr/bin/env python3
"""Computer-assisted step of thm:typical-upper (app:typical): the transfer-vector certificate.

States are words of eight digits from {1, 2, 3, 4} (65536 states). From a state w, appending a
digit d gives the edge to w[1:] + d (262144 edges) with weight exp(f_hat), where f_hat is
    f = t * g(a, xi, u) - beta * log(a + u),  t = 4, beta = s + t c = 197/125 + 4 * 73/125 = 489/125,
evaluated at the fifth digit a of the nine-digit window w d, with xi the least tail beginning with
the last four digits and u the least tail beginning with the first four digits reversed, and
    g(a, xi, u) = (a(a+1)(2a+1)/3 + a(a+1)(xi+u) + a(xi^2+u^2)) / (4 (a + xi + u)^2).
The certificate is a positive integer vector h (stored in positive_vector.json, checked against
its SHA-256) with T h < (999/1000) h, verified row by row in exact integer arithmetic:
logarithms are bounded below by the artanh series (all omitted terms are nonnegative), and
exp(f_hat) is bounded above by rounding f_hat up to the grid 10^-12, evaluating exp(f_hat/16)
by a degree-30 Taylor polynomial with upward rounding at scale 2^80 plus a tail bound, and
squaring four times with upward rounding. The vector was found numerically; the proof uses only
its integer entries.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction as F
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import Checker

SCALE = 1 << 80
GRID = 10 ** 12
TERMS = 30


def ceildiv(n, d):
    if d <= 0:
        raise ValueError("ceildiv needs a positive divisor")
    return -((-n) // d)


def digits(label, M, n):
    out = [0] * n
    for j in range(n - 1, -1, -1):
        out[j] = label % M + 1
        label //= M
    if label != 0:
        raise ValueError("label out of range")
    return out


def tail_min(word):
    """Least value of [0; word, w] over w in [0, 1] (the maps w -> 1/(a + w) alternate)."""
    lo, hi = F(0), F(1)
    for a in reversed(word):
        lo, hi = 1 / (a + hi), 1 / (a + lo)
    return lo


def log_lower(x):
    if x < 1:
        raise ValueError("log_lower needs x >= 1 (all omitted terms nonnegative)")
    z = (x - 1) / (x + 1)
    power = z
    total = F(0)
    for j in range(40):
        total += 2 * power / (2 * j + 1)
        power *= z * z
    return total


def cost(a, xi, u):
    return (F(a * (a + 1) * (2 * a + 1), 3) + a * (a + 1) * (xi + u) + a * (xi * xi + u * u)) / (4 * (a + xi + u) ** 2)


def exp_upper_fixed(f):
    """Integer W with exp(f) <= W / 2^80 (directed rounding)."""
    q = ceildiv(f.numerator * GRID, f.denominator)
    if abs(q) > 8 * GRID:
        raise ValueError("exponent outside [-8, 8]: the series bound does not apply")
    znum, zden = q, 16 * GRID
    term_lo = term_hi = SCALE
    sum_hi = SCALE
    for j in range(1, TERMS + 1):
        den = zden * j
        if znum >= 0:
            term_lo = (term_lo * znum) // den
            term_hi = ceildiv(term_hi * znum, den)
        else:
            term_lo, term_hi = (term_hi * znum) // den, ceildiv(term_lo * znum, den)
        sum_hi += term_hi
    # |f/16| <= 1/2 and e^(1/2) < 2, so the remainder is at most 2 (1/2)^31 / 31! < 1/SCALE.
    if not 2 * SCALE < 2 ** 31 * factorial(31):
        raise ValueError("Taylor remainder bound fails")
    upper = sum_hi + 1
    if upper <= 0:
        raise ValueError("nonpositive exponential bound")
    for _ in range(4):
        upper = ceildiv(upper * upper, SCALE)
    return upper


def load():
    with open(os.path.join(HERE, "certificate.json"), "rb") as fh:
        spec = json.loads(fh.read())
    with open(os.path.join(HERE, spec["vector_file"]), "rb") as fh:
        raw = fh.read()
    return spec, raw


def main():
    ck = Checker("certificate_transfer_73_125", "Exact row-by-row verification of T h < (999/1000) h",
                 {"alphabet": "1..4", "context": "4 + 1 + 3 digits", "rows": "all"})
    spec, raw = load()
    ck.equal("vector SHA-256 matches the certificate", hashlib.sha256(raw).hexdigest(), spec["vector_sha256"])
    h = json.loads(raw)
    M, n = spec["alphabet"], spec["context"]
    s, t, c, lam = (F(*spec[k]) for k in ("s", "t", "c", "lambda"))
    # The parameters of the proof are fixed here, not taken on trust from certificate.json.
    ck.stated("alphabet size M", M, 4)
    ck.stated("context length n", n, 4)
    ck.stated("lambda", lam, F(999, 1000))
    ck.stated("t", t, F(4))
    ck.stated("s", s, F(197, 125))
    ck.stated("c", c, F(73, 125))
    beta = s + t * c
    ck.stated("beta = 197/125 + 4 * 73/125", beta, F(489, 125))
    N = M ** (2 * n)
    ck.stated("states", N, 65536)
    ck.stated("edges", N * M, 262144)
    ck.check("vector entries are positive integers", len(h) == N and all(type(v) is int and v > 0 for v in h))
    future = [tail_min(digits(j, M, n)) for j in range(M ** n)]
    past = [tail_min(list(reversed(digits(j, M, n)))) for j in range(M ** n)]
    logs = {(a, j): log_lower(a + past[j]) for a in range(1, M + 1) for j in range(M ** n)}
    min_gap = None
    max_ratio = F(0)
    for state in range(N):
        past_label = state // M ** n
        a = (state // M ** (n - 1)) % M + 1
        u = past[past_label]
        future_prefix = state % M ** (n - 1)
        next_prefix = state % M ** (2 * n - 1)
        row = 0
        for appended in range(M):
            xi = future[future_prefix * M + appended]
            f_upper = t * cost(a, xi, u) - beta * logs[(a, past_label)]
            ck.check("weight exponent in [-8, 8] (precondition of the exp bound)", -8 <= f_upper <= 8)
            row += exp_upper_fixed(f_upper) * h[next_prefix * M + appended]
        gap = lam.numerator * SCALE * h[state] - lam.denominator * row
        ck.check("row inequality (T h)_w < (999/1000) h_w", gap > 0, state)
        min_gap = gap if min_gap is None else min(min_gap, gap)
        ratio = F(row, SCALE * h[state])
        if ratio > max_ratio:
            max_ratio = ratio
    ck.record("least integer gap", min_gap)
    # The rows are those of the rational matrix of rounded-up weights, so each ratio is an upper
    # bound for the corresponding row ratio of the true matrix T.
    ck.record("largest certified upper bound for a row ratio (exact rational)", max_ratio)
    ck.record("largest certified upper bound for a row ratio (first 10 decimals)",
              "%d.%010d" % divmod((max_ratio.numerator * 10 ** 10) // max_ratio.denominator, 10 ** 10))
    ck.finish()


if __name__ == "__main__":
    main()
