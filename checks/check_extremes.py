#!/usr/bin/env python3
"""Range of Phi(p, r) over units: maximum and harmonic lower bound, comparison with the digit
sum S(p, r) of the continued fraction, the two-sided digit-sum bounds and the restrictions on
minimizers.

Paper results: eq:length, thm:extremes, thm:pq (both decompositions and the constant 59/25),
rem:pq-range (the observed range for p <= 600), prop:order, prop:minimizers; the Dedekind
example of Section 1 (s(8,65) = s(18,65) = 0 with different Phi) and p <= F_{Sigma(p,r)+1} (Section 6).
"""
import os
import sys
from math import comb, gcd
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from semigroup_mass.report import Checker, standard_parser
from semigroup_mass.twogen import Phi_insertion, euclid_chain, quadratic_form, cf_digits, insertion_numbers


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def lucas(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def tau_power_at_most(K, p):
    """tau^K <= p, decided exactly: tau^K = (L_K + F_K sqrt 5) / 2."""
    rhs = 2 * p - lucas(K)
    return rhs >= 0 and 5 * fib(K) ** 2 <= rhs * rhs


def continuants(digits):
    q = {-1: 0, 0: 1}
    for i, a in enumerate(digits, start=1):
        q[i] = a * q[i - 1] + q[i - 2]
    return q


def check_pair(ck, p, r, Phi_value, full_detail):
    ch = euclid_chain(p, r)
    K = ch["K"]
    digits = ch["c"]
    S = sum(digits)
    n = ch["n"]
    ck.equal("digits of the chain (p, r) are the canonical continued fraction of r/p", digits, cf_digits(p, r), (p, r))
    ck.check("eq:length tau^K <= p", tau_power_at_most(K, p), (p, r))
    # thm:extremes
    Hp = sum(F(1, h) for h in range(1, p + 1)) if full_detail else None
    if full_detail:
        ck.check("thm:extremes lower bound p^2 (H_p - 1)/2", F(p * p, 2) * (Hp - 1) <= Phi_value, (p, r))
    ck.check("thm:extremes upper bound binom(p+1,3)", Phi_value <= comb(p + 1, 3), (p, r))
    ck.equal("thm:extremes equality iff r = +-1", Phi_value == comb(p + 1, 3), r in (1, p - 1), (p, r))
    ck.check("thm:extremes alpha <= (p^2-1)/6", 6 * Phi_value <= p * (p * p - 1), (p, r))
    # thm:pq
    dev = F(Phi_value) - F(p * p * S, 6)
    ck.check("thm:pq upper bound 121/288 K p^2", dev <= F(121, 288) * K * p * p, (p, r))
    ck.check("thm:pq lower bound -K p^2/6", dev >= -F(K * p * p, 6), (p, r))
    ck.check("thm:pq refined lower bound -p^2 (K/12 + 59/50)", dev >= -p * p * (F(K, 12) + F(59, 50)), (p, r))
    ck.check("sum 1/n_i <= stated Fibonacci bound", sum(F(1, n[i]) for i in range(1, K + 1)) <= FIB_BOUND, (p, r))
    u = ch["u"]
    for i in range(1, K + 1):
        a = digits[i - 1]
        ck.equal("n_{i-1} u_i + n_i u_{i-1} = p", n[i - 1] * u[i] + n[i] * u[i - 1], p, (p, r, i))
        block = F(u[i] ** 2 * ch["P"][i - 1], p * p) - F(a, 6)
        ck.check("block bound u^2 P / p^2 - a/6 <= a(5a+11)/(12(a+1)^2) <= 121/288",
                 block <= F(a * (5 * a + 11), 12 * (a + 1) ** 2) <= F(121, 288), (p, r, i))
        ck.check("block bound u^2 P / p^2 - a/6 >= -a/(12(a+1)) - 1/(2 n_i)",
                 block >= -F(a, 12 * (a + 1)) - F(1, 2 * n[i]), (p, r, i))
    # record decomposition (lower bound -K p^2 / 6)
    q = continuants(digits)
    if full_detail:
        tot = 0
        for k, (L, R) in enumerate(insertion_numbers(p, r), start=1):
            tot += k * L * R
        ck.equal("Phi = sum_k k A_k B_k", tot, Phi_value, (p, r))
    total = F(0)
    for i in range(1, K + 1):
        a = digits[i - 1]
        Ci = F(n[i] * q[i - 1], 2) * sum((n[i - 1] - j * n[i]) * (2 * q[i - 2] + (2 * j + 1) * q[i - 1] - 1)
                                         for j in range(1, a + 1))
        total += Ci
        ck.check("record block -p^2/6 <= C_i - a_i p^2/6 <= 7 p^2/12",
                 -F(p * p, 6) <= Ci - F(a * p * p, 6) <= F(7 * p * p, 12), (p, r, i))
    ck.equal("Phi = sum_i C_i (record decomposition)", total, Phi_value, (p, r))
    # prop:order
    ck.check("prop:order lower p^2 (S-1)/8 + p/4", F(p * p * (S - 1), 8) + F(p, 4) <= Phi_value, (p, r))
    ck.check("prop:order upper p^2 (S/2 - 3/4) - p/4 + 1/2",
             Phi_value <= p * p * (F(S, 2) - F(3, 4)) - F(p, 4) + F(1, 2), (p, r))
    # prop:minimizers with H = Phi(p, r) (the conditions are monotone in H)
    H = Phi_value
    x = F(6 * H, p * p)
    ck.check("prop:minimizers S <= 1 + floor((8H - 2p)/p^2)", S <= 1 + (8 * H - 2 * p) // (p * p), (p, r))
    ck.check("prop:minimizers every digit < 6H/p^2 + 4", all(a < x + 4 for a in digits), (p, r))
    ck.check("prop:minimizers first and last digit < 6H/p^2 + 2", digits[0] < x + 2 and digits[-1] < x + 2, (p, r))
    rs = pow(r, -1, p)
    ck.check("prop:minimizers min(r, p-r, r*, p-r*) > p/(6H/p^2 + 3)", min(r, p - r, rs, p - rs) > F(p) / (x + 3), (p, r))
    return K


FIB_BOUND = sum(F(1, fib(j)) for j in range(2, 21)) + F(2, fib(21)) + F(2, fib(22))


def main():
    args = standard_parser(__doc__).parse_args()
    PMAX, NLARGE, PRANGE = (40, 100, 100) if args.quick else (300, 2000, 600)
    ck = Checker("extremes", "Maximum, harmonic bound, digit-sum comparison, minimizer restrictions",
                 {"all_reduced_pairs_p_max": PMAX, "deterministic_large_pairs": NLARGE,
                  "pq_range_p_max": PRANGE})
    ck.stated("Fibonacci bound sum_{j=2}^{20} 1/F_j + 2/F_21 + 2/F_22", FIB_BOUND,
              F(21724319459128235137204000223387, 9205445844772861394529630892080))
    ck.check("Fibonacci bound < 59/25", FIB_BOUND < F(59, 25))
    ck.check("max over a >= 1 of a(5a+11)/(12(a+1)^2) is 121/288 at a = 11",
             max(F(a * (5 * a + 11), 12 * (a + 1) ** 2) for a in range(1, 200)) == F(121, 288)
             == F(11 * 66, 12 * 144))
    for K in range(1, 60):
        ck.equal("K/6 < K/12 + 59/50 exactly when K <= 14", F(K, 6) < F(K, 12) + F(59, 50), K <= 14, K)
    npairs = 0
    for p in range(2, PMAX + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            npairs += 1
            check_pair(ck, p, r, Phi_insertion(p, r), True)
    ck.record("reduced_pairs_checked", npairs)
    # Deterministic larger pairs: p = 10^4 + (7919 j^2 mod 990000), r = the first unit at or above
    # floor(p * (j * 0.618033...)) taken as (p * (j * 618034 mod 10^6)) // 10^6.
    for j in range(1, NLARGE + 1):
        p = 10000 + (7919 * j * j) % 990000
        r = max(1, (p * ((618034 * j) % 1000000)) // 1000000)
        while gcd(p, r) != 1:
            r += 1
        if r >= p:
            r = 1
        check_pair(ck, p, r, quadratic_form(p, r)[0], False)
    # rem:pq-range: the ratio (Phi - p^2 S/6)/(K p^2) over all units, 2 <= p <= PRANGE.
    # All pairs attaining the least and the largest ratio are kept, so a tie cannot be missed.
    lo = hi = None
    lo_at = []
    hi_at = []
    for p in range(2, PRANGE + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            digits = cf_digits(p, r)
            ratio = F(6 * quadratic_form(p, r)[0] - p * p * sum(digits), 6 * len(digits) * p * p)
            if lo is None or ratio < lo:
                lo, lo_at = ratio, [[p, r]]
            elif ratio == lo:
                lo_at.append([p, r])
            if hi is None or ratio > hi:
                hi, hi_at = ratio, [[p, r]]
            elif ratio == hi:
                hi_at.append([p, r])
    ck.stated("rem:pq-range least ratio and every (p, r) attaining it", [lo, lo_at], [F(-1, 12), [[2, 1]]])
    if PRANGE == 600:
        ck.stated("rem:pq-range every (p, r) attaining the largest ratio", hi_at, [[592, 81], [592, 95]])
        ck.check("rem:pq-range largest ratio in [0.14087, 0.14088)", F(14087, 100000) <= hi < F(14088, 100000))
    ck.record("rem:pq-range largest ratio and every (p, r) attaining it", [hi, hi_at])
    # Section 6, last paragraph: p <= F_{Sigma(p,r)+1}, with equality at (F_n, F_{n-1}).
    fibs = [0, 1]
    while len(fibs) < 400:
        fibs.append(fibs[-1] + fibs[-2])
    for p in range(2, 301):
        for r in range(1, p):
            if gcd(p, r) == 1:
                ck.check("p <= F_{Sigma(p,r)+1}", p <= fibs[sum(cf_digits(p, r)) + 1], (p, r))
    for n in range(3, 30):
        ck.equal("F_n = F_{Sigma(F_n,F_{n-1})+1}", fibs[sum(cf_digits(fibs[n], fibs[n - 1])) + 1], fibs[n], n)
    # Section 1, Reciprocity: Phi is not a function of the Dedekind sum and p.
    def saw(x):
        x = x - (x.numerator // x.denominator)
        return F(0) if x == 0 else x - F(1, 2)
    def dedekind(h, k):
        return sum((saw(F(i, k)) * saw(F(h * i, k)) for i in range(1, k)), F(0))
    ck.stated("s(8,65), s(18,65), Phi(65,8), Phi(65,18)",
              [dedekind(8, 65), dedekind(18, 65), Phi_insertion(65, 8), Phi_insertion(65, 18)], [0, 0, 12048, 8875])
    ck.finish()


if __name__ == "__main__":
    main()
