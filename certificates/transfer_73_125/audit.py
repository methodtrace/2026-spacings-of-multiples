#!/usr/bin/env python3
"""Independent audit of the transfer-vector certificate (thm:typical-upper).

Does not reuse the verifier's tail recursion, cost formula or exponential routine:
  (1) every 4-digit tail endpoint is recomputed from 2 x 2 matrix products;
  (2) the block cost g is recomputed as the direct sum over the a stages of the block,
      sum_l ((a + xi - l)^2 + (1 + u + l)^2) / (4 (a + xi + u)^2), and compared with the closed form;
  (3) exp is bounded above by an exact rational degree-32 Taylor polynomial with tail bound;
      on 129 signed test exponents this bound is compared with the verifier's fixed-point bound;
  (4) the row inequality is re-proved with these independent bounds on a deterministic set of
      rows: the first, the last, the middle, and every 409th state (163 rows in all).
"""
import importlib.util
import json
import os
import sys
from fractions import Fraction as F
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import Checker


def decode(label, M, n):
    word = []
    for _ in range(n):
        label, dgt = divmod(label, M)
        word.append(dgt + 1)
    if label != 0:
        raise ValueError("label out of range")
    return list(reversed(word))


def matrix_interval(word):
    a, b, c, d = 1, 0, 0, 1
    for dgt in word:
        a, b, c, d = b, a + b * dgt, d, c + d * dgt
    return sorted((F(b, d), F(a + b, c + d)))


def log_lower(x):
    z = (x - 1) / (x + 1)
    return 2 * sum((z ** (2 * j + 1) / F(2 * j + 1) for j in range(40)), F(0))


def exp_upper_exact(e):
    if not -8 <= e <= 8:
        raise ValueError("exponent outside [-8, 8]: the series bound does not apply")
    grid = 10 ** 12
    e = F(-((-e.numerator * grid) // e.denominator), grid)
    z = e / 16
    poly = sum((z ** j / F(factorial(j)) for j in range(33)), F(0))
    return (poly + F(2, 2 ** 33 * factorial(33))) ** 16


def direct_cost(a, xi, u):
    return sum((F((a + xi - l) ** 2 + (1 + u + l) ** 2, 1) / (4 * (a + xi + u) ** 2) for l in range(a)), F(0))


def main():
    spec_v = importlib.util.spec_from_file_location("transfer_verifier", os.path.join(HERE, "verify.py"))
    ver = importlib.util.module_from_spec(spec_v)
    spec_v.loader.exec_module(ver)
    ck = Checker("certificate_transfer_73_125_audit", "Independent audit of the transfer certificate",
                 {"rows": "first, last, middle and every 409th state"})
    with open(os.path.join(HERE, "certificate.json"), "rb") as fh:
        spec = json.loads(fh.read())
    with open(os.path.join(HERE, spec["vector_file"]), "rb") as fh:
        h = json.loads(fh.read())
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
    for num in range(-64, 65):
        e = F(num, 8)
        ck.check("exact exp bound <= fixed-point exp bound", exp_upper_exact(e) <= F(ver.exp_upper_fixed(e), ver.SCALE), num)
    for label in range(M ** n):
        w = decode(label, M, n)
        ck.equal("tail endpoint by matrices = verifier tail", matrix_interval(w)[0], ver.tail_min(w), label)
        ck.equal("reversed tail endpoint by matrices = verifier tail", matrix_interval(w[::-1])[0], ver.tail_min(w[::-1]), label)
    N = M ** (2 * n)
    rows = sorted({0, N - 1, N // 2} | set(range(0, N, 409)))
    for state in rows:
        word = decode(state, M, 2 * n)
        u = matrix_interval(word[:n][::-1])[0]
        a = word[n]
        total = F(0)
        for appended in range(1, M + 1):
            xi = matrix_interval(word[n + 1:] + [appended])[0]
            nxt = 0
            for b in word[1:] + [appended]:
                nxt = M * nxt + b - 1
            g = direct_cost(a, xi, u)
            ck.equal("direct block cost = closed form g", g, ver.cost(a, xi, u), (state, appended))
            total += exp_upper_exact(t * g - beta * log_lower(a + u)) * h[nxt]
        ck.check("row inequality with independent bounds", total < lam * h[state], state)
    ck.record("rows re-proved independently", len(rows))
    ck.finish()


if __name__ == "__main__":
    main()
