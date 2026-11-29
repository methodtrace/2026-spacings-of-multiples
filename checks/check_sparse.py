#!/usr/bin/env python3
"""The elementary no-flip penalty (lem:noflip) as a statement about Phi, checked on every
reduced pair, together with the computer-assisted penalty inequality (thm:penalty) as a
consistency check on the same range.

    Phi(p,r)/p^2 >= C_g log(p/2) + 1/8 + 1/(4p) + N_0/1080000          (lem:noflip, thm:sparse)
    Phi(p,r)/p^2 >= C_g log p + (E - 1)/250 - D + 1/(4p),  r <= p/2      (thm:penalty)

N_0 is the number of no-flip steps of the subtractive path, E = sum (a_i - 1) over the
canonical continued fraction of p/r, and D = (4/5) C_g log 2 - 1/40. Every logarithm and C_g
enters through rational interval bounds, so a reported pass is a proof for the pairs checked.

The word count behind the bound O((log X)^69) of thm:penalty (app:penalty, Counting) is checked
on short words: for r < p/2 the first and the last digit of p/r are at least 2; the words of
length k >= 2 with these two digits at least 2 and excess sum (a_i - 1) at most e number
binom(k + e - 2, e - 2); and sum_{k=2}^{L} binom(k + 68, 68) = binom(L + 69, 69) - 70.
It also checks the scale statements of rem:scale: that explicit count is at least X for X <= 10^83;
the final majorant of the count in app:sparse is at least X for X <= 10^900000; and the value
Phi/p^2 - C_g log p = -0.22044... for the one-defect word [2; 1^40, 2, 1^40, 2], the
increment 0.02188... per further interior digit 2 thirty digits apart, and the value -0.00163...
with eleven interior digits 2.
"""
import os
import sys
from itertools import product
from math import comb, gcd
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from semigroup_mass.report import Checker, standard_parser
from semigroup_mass.exact import log_bounds, golden_constant_bounds, decimal_floor
from semigroup_mass.twogen import quadratic_form, cf_digits
from semigroup_mass.action import no_flip_count

C_LO, C_HI = golden_constant_bounds(160)


def main():
    args = standard_parser(__doc__).parse_args()
    PEND = 100 if args.quick else 200
    KMAX, EMAX = (4, 6) if args.quick else (5, 7)
    ck = Checker("sparse", "No-flip penalty inequality and penalty inequality on all reduced pairs p < bound",
                 {"p_less_than": PEND, "word_count_length_max": KMAX, "word_count_excess_max": EMAX})
    ck.check("eps_0 = 1/10800000 and 1/1080000 = (1/3)(1/360000)", F(1, 1080000) == F(1, 3) * F(1, 360000))
    L2_LO, L2_HI = log_bounds(F(2), 160)
    D_HI = F(4, 5) * C_HI * L2_HI - F(1, 40)
    ck.check("D = (4/5) C_g log 2 - 1/40 < 277/1000", D_HI < F(277, 1000))
    # Counting step of thm:penalty at eps = 0: E < 281/4, so E <= 70; words of length k >= 2
    # have first and last digit at least 2, which leaves at most 68 units of excess to place.
    ck.check("E < 281/4 forces E <= 70", F(281, 4) < 71)
    for k in range(2, KMAX + 1):
        for e in range(2, EMAX + 1):
            words = sum(1 for w in product(range(1, e + 2), repeat=k)
                        if w[0] >= 2 and w[-1] >= 2 and sum(a - 1 for a in w) <= e)
            ck.equal("words of length k, first and last digit >= 2, excess <= e: binom(k+e-2, e-2)",
                     words, comb(k + e - 2, e - 2), (k, e))
    for L in range(2, 201):
        ck.equal("sum_{k=2}^{L} binom(k+68, 68) = binom(L+69, 69) - 70",
                 sum(comb(k + 68, 68) for k in range(2, L + 1)), comb(L + 69, 69) - 70, L)
    worst = None
    worst_pen = None
    npairs = 0
    for p in range(2, PEND):
        lp2 = log_bounds(F(p, 2), 160)
        lp = log_bounds(F(p), 160)
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            npairs += 1
            val = F(quadratic_form(p, r)[0], p * p)
            rr = min(r, p - r)
            N0 = no_flip_count(p, r)
            digits = cf_digits(p, rr)
            E = sum(a - 1 for a in digits)
            if p > 2:
                ck.equal("N_0 = E - 1 (prop:action)", N0, E - 1, (p, r))
                if len(digits) == 1:
                    ck.check("one-digit word: r = 1 and E = p - 1", rr == 1 and digits == [p] and E == p - 1, (p, r))
                else:
                    ck.check("first and last digit of p/r are at least 2 when r < p/2",
                             digits[0] >= 2 and digits[-1] >= 2, (p, r))
            base = F(1, 8) + F(1, 4 * p) + F(N0, 1080000)
            if p == 2:
                ck.equal("equality at p = 2", val, base, (p, r))
                continue
            resid_lo = val - (C_HI * lp2[1] + base)
            ck.check("sparse inequality, strict for p >= 3", resid_lo > 0, (p, r))
            if worst is None or resid_lo < worst[0]:
                worst = (resid_lo, p, r)
            pen_lo = val - (C_HI * lp[1] + F(E - 1, 250) - (F(4, 5) * C_LO * L2_LO - F(1, 40)) + F(1, 4 * p))
            ck.check("thm:penalty inequality (consistency)", pen_lo >= 0, (p, r))
            if worst_pen is None or pen_lo < worst_pen[0]:
                worst_pen = (pen_lo, p, r)
    ck.record("pairs_checked", npairs)
    ck.record("least residual of the sparse inequality (lower bound, 10 decimals), p, r",
              [decimal_floor(worst[0], 10), worst[1], worst[2]])
    ck.record("least residual of the penalty inequality (lower bound, 10 decimals), p, r",
              [decimal_floor(worst_pen[0], 10), worst_pen[1], worst_pen[2]])
    # rem:scale: the explicit bound of app:penalty (Counting, eps = 0), 70 + sum_{2<=k<=A log X}
    # binom(k+68, 68) with A = 1/log tau, is at least X for every X <= 10^83. It is constant for
    # tau^K <= X < tau^(K+1) (K = floor(A log X)), so it suffices that its value at K is at least
    # tau^(K+1), checked as >= tau_upper^(K+1), for K <= 396, and that its value at K = 397 is at
    # least 10^83, which suffices because 398 log tau > 83 log 10, so X <= 10^83 has K <= 397.
    from semigroup_mass.exact import sqrt_bounds
    s5lo, s5hi = sqrt_bounds(5, 160)
    tau_hi = (1 + s5hi) / 2
    tau_lo = (1 + s5lo) / 2
    ltlo = log_bounds(tau_lo, 160)[0]
    l10hi = log_bounds(F(10), 160)[1]
    ck.check("rem:scale: 398 log tau > 83 log 10", 398 * ltlo > 83 * l10hi)
    count, ok = 70, True
    for K in range(1, 398):
        if K >= 2:
            count += comb(K + 68, 68)
        ok = ok and (count >= (tau_hi ** (K + 1) if K <= 396 else 10 ** 83))
    ck.check("rem:scale: explicit count 70 + sum binom(k+68,68) >= X for all X <= 10^83", ok)
    # rem:scale: the final majorant L e^{1/31} X^theta (32e)^{D_1} of the count in app:sparse exceeds X for every X <= 10^900000: X^(1-theta) < (32e)^{D_1} there, since
    # (1 - theta) * 900000 log 10 < D_1 log(32 e), D_1 = 1080000 (C_g log 2 - 1/8) + 1. The bound is at
    # least X^theta (32e)^{D_1} (L >= 1, e^{1/31} >= 1), and X^(1-theta) increases in X.
    l31lo, l31hi = log_bounds(F(31), 128)
    l2lo, l2hi = log_bounds(F(2), 128)
    l32lo, _ = log_bounds(F(32), 128)
    l10lo2, l10hi2 = log_bounds(F(10), 128)
    clo, chi = golden_constant_bounds(160)
    one_minus_theta_hi = 1 - (1 + l31lo) / 10
    D1_lo = 1080000 * (clo * l2lo - F(1, 8)) + 1
    ck.check("rem:scale: (1 - theta) * 900000 log 10 < D_1 log(32 e)",
             one_minus_theta_hi * 900000 * l10hi2 < D1_lo * (l32lo + 1))
    # rem:scale: the one-defect words [2; 1^k, 2, 1^k, 2]: Phi/p^2 - C_g log p at k = 40, 6 decimals.
    w = [2] + [1] * 40 + [2] + [1] * 40 + [2]
    num, den = 1, 0
    for a in reversed(w):
        num, den = a * num + den, num
    pk, rk = num, den
    Phik = quadratic_form(pk, rk)[0]
    llo, lhi = log_bounds(F(pk), 128)
    vlo, vhi = F(Phik, pk * pk) - chi * lhi, F(Phik, pk * pk) - clo * llo
    ck.stated("rem:scale: one-defect word k = 40: Phi/p^2 - C_g log p, 6 decimals (lower, upper)",
              [decimal_floor(vlo, 6), decimal_floor(vhi, 6)], ["-0.220444", "-0.220444"])
    # rem:scale: multi-defect words [2; (1^30, 2)^(k+1)]: value at k = 0..11, increments, k = 11.
    vals = []
    for k in range(12):
        w = [2] + ([1] * 30 + [2]) * (k + 1)
        num, den = 1, 0
        for a in reversed(w):
            num, den = a * num + den, num
        Phik = quadratic_form(num, den)[0]
        llo, lhi = log_bounds(F(num), 128)
        vals.append((F(Phik, num * num) - chi * lhi, F(Phik, num * num) - clo * llo))
    incs = [(vals[k][0] - vals[k - 1][1], vals[k][1] - vals[k - 1][0]) for k in range(2, 12)]
    ck.stated("rem:scale: multi-defect words: increment per further interior 2, 5 decimals (min, max)",
              [decimal_floor(min(i[0] for i in incs), 5), decimal_floor(max(i[1] for i in incs), 5)],
              ["0.02188", "0.02188"])
    ck.stated("rem:scale: multi-defect word with 11 interior 2s: Phi/p^2 - C_g log p, 5 decimals",
              [decimal_floor(vals[11][0], 5), decimal_floor(vals[11][1], 5)], ["-0.00164", "-0.00164"])
    ck.check("rem:scale: multi-defect word with 11 interior 2s is below 0", vals[11][1] < 0)
    ck.finish()


if __name__ == "__main__":
    main()
