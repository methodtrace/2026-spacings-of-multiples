#!/usr/bin/env python3
"""Computer-assisted proof of prop:counterexample (p = 221688), part 2: verifier.

Independently of the table writer, this
  (1) counts the units by Euler's totient and checks that the table lists each exactly once;
  (2) recomputes Phi(p, r) for every unit by a different exact formula, the integer action summed
      over the quotient blocks of the subtractive Euclidean path (prop:action), and the digit sum
      from the stage count, and compares with every row of the table;
  (3) evaluates Phi(p, r) for one minimizer of Phi and one minimizer of S directly from
      Definition def:phi (insert the orbit points one at a time and split circular spacings),
      using no Euclidean formula at all;
  (4) evaluates Phi(p, r) for a deterministic sample of 128 units (the eight minimizers named in
      prop:counterexample and 120 units evenly spaced through the table) by the insertion identity
      Phi = sum_j j L_j R_j (eq:insertion), which uses running minima of the orbit only, O(p) per
      unit, and compares with the table;
  (5) asserts the statement of prop:counterexample, and the value m(p)/(p^2 log p) = 0.5405...
      used in the abstract and in rem:scale.
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import ROOT, Checker
from semigroup_mass.action import Phi_grouped

P = 221688


def totient(n):
    value, rest, f = n, n, 2
    while f * f <= rest:
        if rest % f == 0:
            value -= value // f
            while rest % f == 0:
                rest //= f
        f += 1
    if rest > 1:
        value -= value // rest
    return value


class Fenwick:
    """Counts of inserted residues, with prefix sums and k-th smallest element."""

    def __init__(self, n):
        self.n = n
        self.tree = [0] * (n + 1)
        self.top = 1 << (n.bit_length() - 1)

    def add(self, x):
        k = x + 1
        while k <= self.n:
            self.tree[k] += 1
            k += k & -k

    def prefix(self, x):
        k = x + 1
        total = 0
        while k:
            total += self.tree[k]
            k -= k & -k
        return total

    def kth(self, rank):
        idx, step = 0, self.top
        while step:
            nxt = idx + step
            if nxt <= self.n and self.tree[nxt] < rank:
                idx = nxt
                rank -= self.tree[nxt]
            step >>= 1
        return idx


def phi_by_definition(p, r):
    """Phi(p, r) = sum_h phi_{p,r}(h); inserting a point that splits a spacing L + R lowers
    phi by L R (the spacings themselves are read from the inserted point set)."""
    pts = Fenwick(p)
    pts.add(0)
    level = p * (p - 1) // 2
    total = level
    for h in range(1, p):
        x = h * r % p
        rank = pts.prefix(x)
        left = pts.kth(rank)
        right = pts.kth(rank + 1) if rank < h else p
        L, R = x - left, right - x
        assert L > 0 and R > 0
        level -= L * R
        total += level
        pts.add(x)
    assert level == 0
    return total


def main():
    ck = Checker("certificate_minimizer_221688", "Verifier for prop:counterexample (p = 221688)", {"p": P})
    path = os.path.join(ROOT, "outputs", "certificates", "minimizer_221688_units.csv")
    with open(path, "rb") as fh:
        raw = fh.read()
    lines = raw.decode("ascii").splitlines()
    ck.equal("table header", lines[0], "r,Phi,S")
    rows = [tuple(int(x) for x in line.split(",")) for line in lines[1:]]
    ck.stated("number of units = Euler totient of p", len(rows), totient(P))
    ck.stated("Euler totient of 221688", totient(P), 73872)
    from math import gcd
    ck.equal("table lists every unit once, in order", [r for (r, _, _) in rows], [r for r in range(1, P) if gcd(r, P) == 1])
    for (r, phi, s) in rows:
        g, stages = Phi_grouped(P, r)
        ck.equal("Phi by grouped action (prop:action) = table (thm:closed-form)", g, phi, r)
        ck.equal("digit sum = stage count + 2 = table", stages, s, r)
    m = min(phi for (_, phi, _) in rows)
    s_min = min(s for (_, _, s) in rows)
    argmin_phi = [r for (r, phi, _) in rows if phi == m]
    argmin_s = [r for (r, _, s) in rows if s == s_min]
    ck.stated("m(221688)", m, 326994450836)
    ck.stated("Phi minimizers", argmin_phi, [65003, 91645, 130043, 156685])
    ck.stated("digit sums of the Phi minimizers", sorted({s for (r, _, s) in rows if r in argmin_phi}), [29])
    ck.stated("s(221688)", s_min, 28)
    ck.stated("S minimizers", argmin_s, [84859, 84883, 136805, 136829])
    ck.stated("Phi at each S minimizer", sorted({phi for (r, phi, _) in rows if r in argmin_s}), [327143115683])
    ck.stated("the two minimizer sets are disjoint", set(argmin_phi) & set(argmin_s), set())
    ck.record("difference (not stated in the paper)", 327143115683 - 326994450836)
    ck.equal("definition check on small cases", [phi_by_definition(5, 2), phi_by_definition(23, 5), phi_by_definition(7, 2)],
             [17, 828, 43])
    ck.stated("Phi(221688, 65003) from the definition", phi_by_definition(P, 65003), 326994450836)
    ck.stated("Phi(221688, 84859) from the definition", phi_by_definition(P, 84859), 327143115683)
    from semigroup_mass.twogen import cf_digits, Phi_insertion
    named = argmin_phi + argmin_s
    step = len(rows) // 120
    sample = sorted(set(named) | {rows[k * step][0] for k in range(120)})
    table = {r: phi for (r, phi, _) in rows}
    for r in sample:
        ck.equal("Phi by the insertion identity = table (sample)", Phi_insertion(P, r), table[r], r)
    ck.record("insertion-identity sample size", len(sample))
    ck.stated("65003/221688 continued fraction", cf_digits(P, 65003), [3, 2, 2, 3, 2, 3, 2, 2, 2, 1, 1, 2, 2, 2])
    ck.stated("84859/221688 continued fraction", cf_digits(P, 84859),
              [2, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 4, 1, 2, 1, 1, 1, 1, 2])
    ck.record("table_sha256", hashlib.sha256(raw).hexdigest())
    # rem:scale and the abstract: m(p)/(p^2 log p) = 0.5405... at p = 221688, below C_g.
    from fractions import Fraction as F
    from semigroup_mass.exact import log_bounds, golden_constant_bounds, decimal_floor
    llo, lhi = log_bounds(F(P), 128)
    clo, chi = golden_constant_bounds(160)
    rlo, rhi = F(m, P * P) / lhi, F(m, P * P) / llo
    ck.stated("m(p)/(p^2 log p) at p = 221688, 4 decimals (lower, upper)",
              [decimal_floor(rlo, 4), decimal_floor(rhi, 4)], ["0.5405", "0.5405"])
    ck.check("m(p)/(p^2 log p) < C_g at p = 221688", rhi < clo)
    ck.finish()


if __name__ == "__main__":
    main()
