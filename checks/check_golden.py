#!/usr/bin/env python3
"""The golden-ratio lower bound and its elementary proof.

Paper results: the constant C_g, prop:action (action identity, logarithm identity, boundary
range, step counts, reversed path), lem:outside and lem:noflip (at every state met), lem:stencil
and lem:discharge (at every step met), thm:golden (the inequality for every reduced pair up to
the bound, equality at p = 2; the Fibonacci path and limit data), and the exact constants and
polynomial identities of the appendix proofs (app:golden, app:sparse, app:penalty). For rem:scale
it also finds the p up to the bound with m(p) > C_g p^2 log p (only 506 for p <= 3000) and checks
that m(506)/(506^2 log 506) is below C_g + 1/750.
"""
import os
import sys
from math import gcd, factorial
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from semigroup_mass.report import Checker, standard_parser
from semigroup_mass.exact import (log_bounds, golden_constant_bounds, sqrt_bounds, decimal_floor, decimal_ceil, T, Z)
from semigroup_mass.twogen import Phi_insertion, quadratic_form, cf_digits
from semigroup_mass.action import (path, states, Gamma, Phi_action, boundary_term, lambda_product_identity,
                                   f_majorant)

KAPPA = F(5441, 10000)
C_LO, C_HI = golden_constant_bounds(160)


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def rho_bounds(x, y, bits=64):
    """Interval for rho = Gamma - C_g Lambda with one logarithm of (1+1/x)(1+1/y)."""
    g = Gamma(x, y)
    lo, hi = log_bounds((1 + 1 / x) * (1 + 1 / y), bits)
    return g - C_HI * hi / 2, g - C_LO * lo / 2


def sign_of_rho(x, y):
    for bits in (64, 160, 400):
        lo, hi = rho_bounds(x, y, bits)
        if lo > 0 or hi < 0 or (lo == hi):
            return lo, hi
    raise AssertionError("undecided residual sign at %r" % ((x, y),))


def sigma_f(x, y):
    return 1 / (x - 1), 1 + 1 / y


def sigma_f_inv(x, y):
    return 1 + 1 / x, 1 / (y - 1)


def stencil_lower_bound(x, y):
    """Lower bound of rho(sigma_f^{-1}(x,y)) + 3 rho(x,y) + rho(sigma_f(x,y)) via one logarithm."""
    pts = [sigma_f_inv(x, y), (x, y), sigma_f(x, y)]
    weights = [1, 3, 1]
    rational = sum((w * Gamma(a, b) for w, (a, b) in zip(weights, pts)), F(0))
    prod = F(1)
    for w, (a, b) in zip(weights, pts):
        prod *= ((1 + 1 / a) * (1 + 1 / b)) ** w
    for bits in (64, 160, 400):
        lo, hi = log_bounds(prod, bits)
        low = rational - C_HI * hi / 2
        if low >= 0:
            return low, rational, prod
    return low, rational, prod


def appendix_constants(ck):
    """Exact rational facts used in the appendix proofs."""
    ck.check("2.236067^2 < 5 < 2.236068^2", F(2236067, 10 ** 6) ** 2 < 5 < F(2236068, 10 ** 6) ** 2)
    a = F(1236067, 5236067)
    ck.check("log tau > 2(a + a^3/3 + a^5/5 + a^7/7) > 0.4812, a = 1236067/5236067",
             2 * (a + a ** 3 / 3 + a ** 5 / 5 + a ** 7 / 7) > F(4812, 10000))
    ck.check("tau > (1 + 2.236067)/2 and that point maps to a", ((F(3236067, 2 * 10 ** 6)) - 1) / ((F(3236067, 2 * 10 ** 6)) + 1) == a)
    ck.check("C_g < 5.236068/(20 * 0.4812) < kappa = 5441/10000", F(5236068, 10 ** 6) / (20 * F(4812, 10000)) < KAPPA)
    ck.check("C_g < 5.236068/9.624 < kappa - 1/30000 (5236068*30000 < 16322*9624000)",
             5236068 * 30000 < 16322 * 9624000 and F(5236068, 9624000) < KAPPA - F(1, 30000))
    ck.check("log(3/2) = 2 artanh(1/5) > 2/5 and 3 + sqrt 5 < 6, so C_g < 6/(20 * 2/5) = 3/4 < 4/5",
             (F(3, 2) - 1) / (F(3, 2) + 1) == F(1, 5) and 3 + sqrt_bounds(5, 64)[1] < 6
             and F(6) / (20 * F(2, 5)) == F(3, 4) < F(4, 5))
    ck.check("C_g interval inside (1/2, 0.5441)", F(1, 2) < C_LO and C_HI < KAPPA)
    ck.equal("C_g to 10 decimals (paper: 0.5440502191...)", (decimal_floor(C_LO, 10), decimal_floor(C_HI, 10)),
             ("0.5440502191", "0.5440502191"))
    ck.record("C_g lower bound (12 decimals)", decimal_floor(C_LO, 12))
    # rational majorant f(u) for log(1 + 1/u)
    for u in range(1, 60):
        w = F(1, 2 * u + 1)
        ck.equal("f(u) = 2w + 2w^3/(3(1-w^2)), w = 1/(2u+1)", f_majorant(u), 2 * w + 2 * w ** 3 / (3 * (1 - w * w)), u)
        ck.equal("f(u) = (1/u + 1/(u+1) + 8/(2u+1))/6", f_majorant(u), (F(1, u) + F(1, u + 1) + F(8, 2 * u + 1)) / 6, u)
        lo, hi = log_bounds(1 + F(1, u), 96)
        ck.check("f(u) > log(1 + 1/u)", f_majorant(u) > hi, u)
    ck.equal("f(2) = 73/180", f_majorant(2), F(73, 180))
    # app:sparse
    ck.check("partial sum sum_{j<=4} 4^j/j! = 103/3 > 31", sum(F(4 ** j, factorial(j)) for j in range(5)) == F(103, 3) > 31)
    # app:penalty constants
    a = F(1, 3)
    ck.check("log 2 <= 2(a + a^3/3 + a^5/5) + 2a^7/(7(1-a^2)) < 1733/2500, a = 1/3",
             2 * (a + a ** 3 / 3 + a ** 5 / 5) + 2 * a ** 7 / (7 * (1 - a * a)) < F(1733, 2500))
    ck.check("D < (4/5) kappa (1733/2500) - 1/40 = 8648003/31250000 < 277/1000",
             F(4, 5) * KAPPA * F(1733, 2500) - F(1, 40) == F(8648003, 31250000) < F(277, 1000))
    a = F(5, 21)
    ck.check("sqrt 5 < 9/4 and tau < 13/8", F(9, 4) ** 2 > 5 and (1 + F(9, 4)) / 2 == F(13, 8))
    ck.check("log(13/8) <= 2a + 2a^3/(3(1-a^2)) < 1/2, a = 5/21 (so C_g > 1/2)",
             (F(13, 8) - 1) / (F(13, 8) + 1) == a and 2 * a + 2 * a ** 3 / (3 * (1 - a * a)) < F(1, 2))
    ck.check("log 3 < 2(1/2 + 1/24) + 2(1/2)^5/(5 * 3/4) = 11/10",
             2 * (F(1, 2) + F(1, 24)) + 2 * F(1, 2) ** 5 / (5 * F(3, 4)) == F(11, 10))
    ck.check("11/9 - kappa * 11/5 = 11341/450000 > 1/40", F(11, 9) - KAPPA * F(11, 5) == F(11341, 450000) > F(1, 40))
    ck.check("u(1+u) <= 3/4 < 2 C_g for u <= 1/2", F(1, 2) * F(3, 2) == F(3, 4) < 2 * C_LO)
    ck.check("E < 250 eps log p + 250 D + 1 and 250 (277/1000) + 1 = 281/4", 250 * F(277, 1000) + 1 == F(281, 4))
    ck.check("1/log tau < 25/12 since log tau > 0.4812 > 12/25", F(4812, 10000) > F(12, 25))
    ck.check("sum_{j<=11} 7^j/j! > 1000 (log 1000 < 7)", sum(F(7 ** j, factorial(j)) for j in range(12)) > 1000)
    ck.check("7/800 + 25/(12*999) < 1/90", F(7, 800) + F(25, 12 * 999) < F(1, 90))
    ck.check("sum_{j<=9} (39/20)^j/j! > 7 (log 7 < 39/20)", sum(F(39, 20) ** j / factorial(j) for j in range(10)) > 7)
    b = F(1, 13)
    ck.check("log(7/6) = 2 artanh(1/13) < 31/200", (F(7, 6) - 1) / (F(7, 6) + 1) == b and
             log_bounds(F(7, 6), 96)[1] < F(31, 200))
    ck.check("13/20 + 31/96 < 39/40", F(13, 20) + F(31, 96) < F(39, 40))
    ck.check("250 * (1/200000) * 7 = 7/800", 250 * F(1, 200000) * 7 == F(7, 800))
    ck.check("250 * (1/750) * 39/20 = 13/20", 250 * F(1, 750) * F(39, 20) == F(13, 20))
    ck.check("2 * 0.7889 - 0.001 - 197/125 = 1/1250", 2 * F(7889, 10000) - F(1, 1000) - F(197, 125) == F(1, 1250))
    ck.check("4 * 73/125 - 489/125 = -197/125 and 197/125 + 4*73/125 = 489/125",
             4 * F(73, 125) - F(489, 125) == -F(197, 125) and F(197, 125) + 4 * F(73, 125) == F(489, 125))
    ck.check("(5/6 + 121/288)/log tau about 2.605 (bounds)",
             F(2604, 1000) < (F(5, 6) + F(121, 288)) / log_bounds(sqrt_bounds(5, 96)[1] / 2 + F(1, 2), 96)[1]
             and (F(5, 6) + F(121, 288)) / log_bounds(sqrt_bounds(5, 96)[0] / 2 + F(1, 2), 96)[0] < F(2606, 1000))
    ck.check("g(a,0,0) = (a+1)(2a+1)/(12a) <= 15/16 for a in 1..4",
             max(F((a + 1) * (2 * a + 1), 12 * a) for a in range(1, 5)) == F(15, 16))
    ck.check("eight boundary positions contribute at most 8 * 4 * 15/16 = 30", 8 * 4 * F(15, 16) == 30)
    ck.check("(sqrt 40 - 4)/3 < 0.7889 (40 < (3 * 0.7889 + 4)^2)", 40 < (3 * F(7889, 10000) + 4) ** 2)
    Dm, Em = ((0, 1), (1, 1)), ((0, 1), (1, 2))

    def mul(X, Y):
        return tuple(tuple(sum(X[i][k] * Y[k][j] for k in range(2)) for j in range(2)) for i in range(2))
    Dinv = ((-1, 1), (1, 0))
    ck.check("D^{-1} D = I", mul(Dinv, Dm) == ((1, 0), (0, 1)))
    U1 = mul(Dinv, Em)
    ck.equal("D^{-1} E = U_1 = [[1,1],[0,1]]", U1, ((1, 1), (0, 1)))
    U1inv = ((1, -1), (0, 1))
    S1 = mul(mul(mul(Dinv, U1), Dm), mul(U1inv, U1inv))
    ck.equal("(D^{-1} U_1 D) U_1^{-2} = S_1 = [[0,-1],[1,0]]", S1, ((0, -1), (1, 0)))
    for dd in range(0, 6):
        Ud = ((1, dd), (0, 1))
        ck.equal("S_1 U_1^d = [[0,-1],[1,d]]", mul(S1, Ud), ((0, -1), (1, dd)), dd)


def appendix_polynomials(ck):
    """Polynomial identities of app:golden and app:penalty (exact)."""
    s, t = T, Z  # s in the first variable, t in the second
    num = (s * s - 2 * t) * t * (t + s + 1) * (4 * t + 2 * s + 1)
    den = 24 * t * t + 6 * (4 * s + 3) * t + s * (2 * s + 1)
    quintic = num.derivative(1) * den - num * den.derivative(1)
    expected = (-384 * t ** 5 + (96 * s * s - 864 * s - 672) * t ** 4
                + (192 * s ** 3 - 496 * s * s - 944 * s - 360) * t ** 3
                + (120 * s ** 4 - 246 * s * s - 186 * s - 36) * t * t
                + (24 * s ** 5 + 16 * s ** 4 - 22 * s ** 3 - 20 * s * s - 4 * s) * t
                + 4 * s ** 6 + 8 * s ** 5 + 5 * s ** 4 + s ** 3)
    ck.equal("lem:outside quintic N'D - ND' coefficients", quintic, expected)
    # Gamma / ((f(x)+f(y))/2) = R_s(t) at sample points
    for x in [F(1), F(3, 2), F(2), F(5, 2), F(7), F(13, 3)]:
        for y in [F(1), F(2), F(9, 4), F(11, 2)]:
            ss, tt = x + y, x * y
            lhs = Gamma(x, y) / ((f_majorant(x) + f_majorant(y)) / 2)
            rhs = (3 * (ss * ss - 2 * tt) * tt * (tt + ss + 1) * (4 * tt + 2 * ss + 1)
                   / ((ss - 1) ** 2 * (ss + 1) * (24 * tt * tt + 6 * (4 * ss + 3) * tt + ss * (2 * ss + 1))))
            ck.equal("lem:outside ratio Gamma/((f(x)+f(y))/2) = R_s(t)", lhs, rhs, (x, y))
    z = T
    fz = (12 * z * (z + 1) + 1)
    fden = 6 * z * (z + 1) * (2 * z + 1)
    # diagonal x = y = z: Gamma = z^2/(2(2z-1)^2); clear 10000 * 2 (2z-1)^2 * 6 z (z+1)(2z+1)
    diag = 10000 * z * z * fden - 5441 * 2 * (2 * z - 1) ** 2 * fz
    Pd = 60000 * z ** 5 - 171168 * z ** 4 + 30000 * z ** 3 + 174112 * z ** 2 - 43528 * z - 5441
    ck.equal("lem:outside P_d is the cleared diagonal inequality (factor 2)", diag, Pd * 2)
    v = T
    ck.equal("P_d(2+v)", Pd.substitute(2 + v, 0),
             25263 + 335544 * v + 1046080 * v ** 2 + 1060656 * v ** 3 + 428832 * v ** 4 + 60000 * v ** 5)
    # x = 1, y = z: multiply Gamma - kappa (f(1) + f(z))/2 >= 0 by 720000 z^2 (z+1)(2z+1)
    f1 = F(25, 36)
    ck.equal("f(1) = 25/36", f_majorant(1), f1)
    # Gamma(1,z) = (1+z^2)/(4 z^2) and f(z) = fz / (6 z (z+1)(2z+1)).
    P1_built = (720000 * (z + 1) * (2 * z + 1) * (1 + z * z) * F(1, 4)
                - 720000 * z * z * (z + 1) * (2 * z + 1) * KAPPA * f1 / 2
                - KAPPA / 2 * 720000 * z * fz * F(1, 6))
    P1 = 87950 * z ** 4 - 259827 * z ** 3 + 12223 * z ** 2 + 507354 * z + 180000
    ck.equal("lem:outside P_1 is the cleared x = 1 boundary inequality", P1_built, P1)
    ck.equal("P_1(2+v)", P1.substitute(2 + v, 0),
             572184 + 252722 * v + 564061 * v ** 2 + 443773 * v ** 3 + 87950 * v ** 4)
    # x = 2, y = z in [1, 2]: Gamma(2,z) = (4+z^2)/(4(z+1)^2); clear 3600000 z (z+1)^2 (2z+1)
    P2_built = (3600000 * z * (2 * z + 1) * (4 + z * z) * F(1, 4)
                - 3600000 * z * (z + 1) ** 2 * (2 * z + 1) * KAPPA * F(73, 180) / 2
                - KAPPA / 2 * 3600000 * (z + 1) * fz * F(1, 6))
    P2 = 1005614 * z ** 4 - 3044725 * z ** 3 + 1693708 * z ** 2 + 1080817 * z - 163230
    ck.equal("lem:outside P_2 is the cleared x = 2 boundary inequality", P2_built, P2)
    shifted = P2.substitute(v + F(5, 3), 0)
    ck.equal("P_2 at z = 5/3 + v", shifted,
             F(509840, 81) - F(640346, 27) * v + F(9690949, 3) * v ** 2 + F(10978105, 3) * v ** 3 + 1005614 * v ** 4)
    disc = F(640346, 27) ** 2 - 4 * F(9690949, 3) * F(509840, 81)
    ck.equal("discriminant of the quadratic part", disc, -F(58879958258204, 729))
    ck.equal("9690949/3 - (2/3)(10978105/3) = 7116637/9", F(9690949, 3) - F(2, 3) * F(10978105, 3), F(7116637, 9))
    # lem:stencil rational part and logarithm combination at sample points in (1,2)^2
    grid = [F(k, 7) for k in range(8, 14)]
    for x in grid:
        for y in grid:
            ss, tt = x + y, x * y
            pts = [sigma_f_inv(x, y), (x, y), sigma_f(x, y)]
            rat = Gamma(*pts[0]) + 3 * Gamma(*pts[1]) + Gamma(*pts[2])
            ck.equal("lem:stencil rational part (t^2 - 10t + 3s^2 + 1)/(2(s-1)^2)", rat,
                     (tt * tt - 10 * tt + 3 * ss * ss + 1) / (2 * (ss - 1) ** 2), (x, y))
            prod = F(1)
            for w, (a, b) in zip([1, 3, 1], pts):
                prod *= ((1 + 1 / a) * (1 + 1 / b)) ** w
            F0 = lambda w_: (2 * w_ + 1) * (w_ + 1) ** 2 / (w_ * w_)
            ck.equal("lem:stencil logarithms combine to log(Theta(x) Theta(y))", prod, F0(x) * F0(y), (x, y))
            ck.equal("Theta(x)Theta(y) = (4t+2s+1)(t+s+1)^2/t^2", prod,
                     (4 * tt + 2 * ss + 1) * (tt + ss + 1) ** 2 / (tt * tt), (x, y))
    ck.check("(4 - s)(30 s^2 + 76 s - 296) identity",
             all(15 * (20 - s_ * s_) * (2 * s_ - 4) - 16 * (s_ * s_ - 1) == (4 - s_) * (30 * s_ * s_ + 76 * s_ - 296)
                 for s_ in [F(k, 5) for k in range(10, 40)]))
    # app:penalty NN stencil
    for x in [F(2), F(5, 2), F(3), F(7, 2), F(9)]:
        for y in [F(2), F(11, 4), F(4), F(13, 2)]:
            ss, tt = x + y, x * y
            pts = [(x + 1, y - 1), (x, y), (x - 1, y + 1)]
            rat = Gamma(*pts[0]) + 3 * Gamma(*pts[1]) + Gamma(*pts[2])
            ck.equal("NN stencil rational part (5(x^2+y^2)+4)/(4(x+y-1)^2)", rat,
                     (5 * (x * x + y * y) + 4) / (4 * (x + y - 1) ** 2), (x, y))
            prod = F(1)
            for w, (a, b) in zip([1, 3, 1], pts):
                prod *= ((1 + 1 / a) * (1 + 1 / b)) ** w
            fN = lambda w_: (w_ + 2) * (w_ + 1) ** 2 / (w_ * w_ * (w_ - 1))
            ck.equal("NN stencil logarithms combine to log(f_N(x) f_N(y))", prod, fN(x) * fN(y), (x, y))
            ck.equal("f_N(x) f_N(y) in s, t", prod,
                     (tt + 2 * ss + 4) * (tt + ss + 1) ** 2 / (tt * tt * (tt - ss + 1)), (x, y))
    w = 2 + v
    ck.equal("NN diagonal derivative numerator", (5 * w * w + 5 * w - 4) * (2 * w - 1) ** 3
             - 2 * (5 * w + 4) * w * (w + 1) * (w - 1) * (w + 2),
             30 + 439 * v + 941 * v ** 2 + 748 * v ** 3 + 252 * v ** 4 + 30 * v ** 5)
    ck.equal("NN boundary derivative numerator", (5 * w * w + 5 * w - 4) * (w + 1) ** 2
             + 2 * (5 * w - 24) * w * (w - 1) * (w + 2),
             10 + 69 * v + 165 * v ** 2 + 97 * v ** 3 + 15 * v ** 4)
    ck.equal("S_NN(2,2) rational part 11/9 and logarithm argument 81 (so C_g log 9)",
             (Gamma(F(3), F(1)) + 3 * Gamma(F(2), F(2)) + Gamma(F(1), F(3)),
              (1 + F(1, 3)) * 2 * ((F(3, 2)) ** 2) ** 3 * 2 * (1 + F(1, 3))), (F(11, 9), F(81)))


def main():
    args = standard_parser(__doc__).parse_args()
    if args.quick:
        P_ACTION, P_LOCAL, P_GOLDEN, N_FIB = 40, 40, 200, 40
    else:
        P_ACTION, P_LOCAL, P_GOLDEN, N_FIB = 100, 200, 3000, 90
    ck = Checker("golden", "Action identity, local lemmas, golden-ratio inequality, Fibonacci limit, appendix constants",
                 {"action_identity_p_max": P_ACTION, "local_lemmas_p_max": P_LOCAL,
                  "golden_inequality_p_max": P_GOLDEN, "fibonacci_index_max": N_FIB})
    appendix_constants(ck)
    appendix_polynomials(ck)

    # The residual is negative at some states inside (1,2)^2: the example (17/10, 17/10).
    x0 = F(17, 10)
    ck.stated("Gamma(17/10, 17/10)", Gamma(x0, x0), F(289, 1152))
    ck.check("rho(17/10, 17/10) < 0", sign_of_rho(x0, x0)[1] < 0)
    l_lo, l_hi = log_bounds(1 + 1 / x0, 96)
    ck.check("Gamma/Lambda at (17/10, 17/10) lies in (0.5422, 0.5423) and below C_g",
             F(5422, 10000) < Gamma(x0, x0) / l_hi and Gamma(x0, x0) / l_lo < F(5423, 10000) < C_LO)

    # The worked example (p, r) = (8, 5) after the definition of Gamma and Lambda.
    st85, term85 = path(8, 5)
    ck.stated("(8,5) steps (A, B, U, V)", [list(s) for s in st85], [[5, 3, 1, 1], [3, 2, 1, 2], [2, 1, 2, 3]])
    ck.stated("(8,5) states", states(8, 5), [(F(5, 3), F(2)), (F(3, 2), F(3, 2)), (F(2), F(5, 3))])
    ck.stated("(8,5) costs Gamma", [Gamma(x, y) for (x, y) in states(8, 5)], [F(61, 256), F(9, 32), F(61, 256)])
    ck.stated("(8,5) terminal counts, sum of costs, boundary term, Phi(8,5)",
              [list(term85), sum((Gamma(x, y) for (x, y) in states(8, 5)), F(0)), boundary_term(8, 5, term85),
               Phi_insertion(8, 5)], [[5, 3], F(97, 128), F(21, 128), 59])

    # prop:action on all reduced pairs p <= P_ACTION
    nact = 0
    for p in range(2, P_ACTION + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            nact += 1
            Phi_value = Phi_insertion(p, r)
            ck.equal("prop:action Phi(p,r)/p^2 = sum Gamma + boundary", Phi_action(p, r), Phi_value, (p, r))
            ck.check("prop:action sum Lambda = log(p/2)", lambda_product_identity(p, r), (p, r))
            st, term = path(p, r)
            b = boundary_term(p, r, term)
            ck.check("prop:action boundary in [1/8 + 1/(4p), 1/4 - 1/(4p) + 1/(2p^2)]",
                     F(1, 8) + F(1, 4 * p) <= b <= F(1, 4) - F(1, 4 * p) + F(1, 2 * p * p), (p, r))
            if 2 * r <= p:
                digits = cf_digits(p, r)
                S = sum(digits)
                E = sum(a - 1 for a in digits)
                ck.equal("prop:action S - 2 steps", len(st), S - 2, (p, r))
                ck.equal("prop:action E - 1 no-flips", sum(1 for (A, B, U, V) in st if A >= 2 * B), E - 1, (p, r))
            # reversed path s' = (U+V, V, A-B, B) is the path of rho in {U_*, V_*}
            rev = [(U + V, V, A - B, B) for (A, B, U, V) in st][::-1]
            Us, Vs = term
            cands = [rho for rho in (Us, Vs) if 0 < rho < p and path(p, rho)[0] == rev]
            ck.check("prop:action reversed path is the path of U_* or V_*", len(st) == 0 or len(cands) >= 1, (p, r))
            if st:
                rho = cands[0]
                ck.check("rho = +- r^{-1} mod p", (rho * r) % p in (1, p - 1), (p, r))
    ck.record("action_identity_pairs", nact)

    # eq:cocycle (app:typical) for canonical and terminal-one expansions
    ncoc = 0
    for p in range(2, P_ACTION + 1):
        for r in range(1, p):
            if gcd(p, r) != 1:
                continue
            canon = cf_digits(p, r)
            forms = [canon] + ([canon[:-1] + [canon[-1] - 1, 1]] if canon[-1] >= 2 else [])
            for word in forms:
                k = len(word)
                q = {-1: 0, 0: 1}
                for i in range(1, k + 1):
                    q[i] = word[i - 1] * q[i - 1] + q[i - 2]
                ck.equal("expansion has denominator p", q[k], p, (p, r, tuple(word)))
                v = q[k - 1]
                total = F(0)
                prod = F(1)
                for i in range(1, k + 1):
                    a = word[i - 1]
                    u = F(q[i - 2], q[i - 1])
                    xi = F(0)
                    for b in reversed(word[i:]):
                        xi = 1 / (b + xi)
                    total += (F(a * (a + 1) * (2 * a + 1), 3) + a * (a + 1) * (xi + u) + a * (xi * xi + u * u)) / (4 * (a + xi + u) ** 2)
                    prod *= a + u
                ck.equal("eq:cocycle Phi/p^2 = sum g(a_i, xi_i, u_i) - (p+r+v-1)/(4p)", total - F(p + r + v - 1, 4 * p),
                         F(Phi_insertion(p, r), p * p), (p, r, tuple(word)))
                ck.equal("eq:cocycle sum log(a_i + u_i) = log p (product form)", prod, p, (p, r, tuple(word)))
                ncoc += 1
    ck.record("cocycle representations checked", ncoc)

    # Local lemmas at every state met for p <= P_LOCAL.
    nstates = nneg = 0
    min_noflip = None
    for p in range(2, P_LOCAL + 1):
        for r in range(1, p // 2 + 1):
            if gcd(p, r) != 1:
                continue
            xs = states(p, r)
            rho = []
            for j, (x, y) in enumerate(xs):
                nstates += 1
                if max(x, y) >= 2:
                    ck.check("lem:outside Gamma >= kappa (f(x)+f(y))/2 at states with max >= 2",
                             Gamma(x, y) >= KAPPA * (f_majorant(x) + f_majorant(y)) / 2, (p, r, j))
                lo, hi = sign_of_rho(x, y)
                rho.append((lo, hi))
                if x >= 2:
                    ck.check("lem:noflip rho > 1/360000 at no-flip states", lo > F(1, 360000), (p, r, j))
                    min_noflip = lo if min_noflip is None or lo < min_noflip else min_noflip
                if hi < 0:
                    nneg += 1
                    ck.check("negative residual only inside (1,2)^2", 1 < x < 2 and 1 < y < 2, (p, r, j))
                    ck.check("negative residual has flip neighbours on both sides",
                             0 < j < len(xs) - 1 and xs[j - 1] == sigma_f_inv(x, y) and xs[j + 1] == sigma_f(x, y), (p, r, j))
                if 0 < j < len(xs) - 1 and 1 < x < 2 and 1 < y < 2:
                    low, _, _ = stencil_lower_bound(x, y)
                    ck.check("lem:stencil three-point sum >= 0 at interior flip-flip steps", low >= 0, (p, r, j))
            neg = sum((lo for (lo, hi) in rho if hi < 0), F(0))
            pos = sum((lo for (lo, hi) in rho if lo >= 0), F(0))
            ck.check("lem:discharge sum rho >= (1/3) sum of nonnegative rho", neg + F(2, 3) * pos >= 0, (p, r))
    ck.record("states_checked_for_local_lemmas", nstates)
    ck.record("negative_residual_states", nneg)
    ck.record("minimum no-flip residual lower bound (10 decimals)", decimal_floor(min_noflip, 10) if min_noflip else None)

    # thm:golden: min over units for every p <= P_GOLDEN
    worst = None
    npairs = 0
    above = []
    for p in range(2, P_GOLDEN + 1):
        m = min(quadratic_form(p, r)[0] for r in range(1, p) if gcd(p, r) == 1)
        npairs += sum(1 for r in range(1, p) if gcd(p, r) == 1)
        if p == 2:
            ck.equal("thm:golden equality at p = 2", m, 1)
            ck.check("rem:scale: m(2) < C_g 4 log 2", F(1, 4) < C_LO * log_bounds(F(2), 64)[0])
            continue
        lo, hi = log_bounds(F(p, 2), 64)
        rhs_hi = C_HI * p * p * hi + F(p * p, 8) + F(p, 4)
        ok = m > rhs_hi
        ck.check("thm:golden m(p) >= C_g p^2 log(p/2) + p^2/8 + p/4 (strict for p >= 3)", ok, p)
        margin = F(m) / (p * p) - (C_HI * hi + F(1, 8) + F(1, 4 * p))
        worst = (margin, p) if worst is None or margin < worst[0] else worst
        # rem:scale: which p have m(p) > C_g p^2 log p (decided with interval bounds)
        plo, phi_ = log_bounds(F(p), 64)
        if F(m, p * p) > C_HI * phi_:
            above.append(p)
        else:
            ck.check("rem:scale: m(p) > C_g p^2 log p or m(p) < C_g p^2 log p is decided", F(m, p * p) < C_LO * plo, p)
    ck.record("golden inequality pairs (all units, p <= bound)", npairs)
    ck.stated("rem:scale: the p <= bound with m(p) > C_g p^2 log p", above, [506] if P_GOLDEN >= 506 else [])
    if 506 in above:
        m506 = min(quadratic_form(506, r)[0] for r in range(1, 506) if gcd(506, r) == 1)
        llo506, lhi506 = log_bounds(F(506), 96)
        ck.check("rem:scale: m(506)/(506^2 log 506) < C_g + 1/750", F(m506, 506 * 506) / llo506 < C_LO + F(1, 750))
        ck.stated("rem:scale: m(506)/(506^2 log 506), 5 decimals", decimal_floor(F(m506, 506 * 506) / lhi506, 5), "0.54531")
    ck.record("golden inequality least margin m(p)/p^2 - RHS/p^2 (lower bound, 10 decimals) and its p",
              [decimal_floor(worst[0], 10), worst[1]])

    # Fibonacci paths and the limit
    for n in range(4, min(N_FIB, 40) + 1):
        p, r = fib(n), fib(n - 1)
        got = states(p, r) if 2 * r >= p else None
        exp = [(F(fib(n - j - 1), fib(n - j - 2)), F(fib(j + 3), fib(j + 2))) for j in range(0, n - 3)]
        ck.equal("Fibonacci path states x_j = F_{n-j-1}/F_{n-j-2}, y_j = F_{j+3}/F_{j+2}", got, exp, n)
        ck.check("Fibonacci path: every step but the last is a flip",
                 all(x < 2 for (x, _) in exp[:-1]) and exp[-1][0] == 2, n)
        ck.check("Fibonacci ratios lie in [3/2, 2]", all(F(3, 2) <= x <= 2 and F(3, 2) <= y <= 2 for (x, y) in exp), n)
    table = []
    prev = None
    L2_LO, L2_HI = log_bounds(F(2), 128)
    for n in range(10, N_FIB + 1):
        p, r = fib(n), fib(n - 1)
        Ph = quadratic_form(p, r)[0]
        llo, lhi = log_bounds(F(p), 128)
        diff_lo = F(Ph, p * p) - C_HI * lhi
        diff_hi = F(Ph, p * p) - C_LO * llo
        ratio_lo = F(Ph, p * p) / lhi
        ratio_hi = F(Ph, p * p) / llo
        # [diff_lo, diff_hi] encloses the difference; the left end of the target interval is
        # replaced by an upper bound for 1/8 - C_g log 2, so a pass proves the stated inclusion.
        ck.check("Phi(F_n,F_{n-1})/F_n^2 - C_g log F_n lies in [1/8 - C_g log 2, 1/2]",
                 F(1, 8) - C_LO * L2_LO <= diff_lo and diff_hi <= F(1, 2), n)
        if prev is not None and n >= 30:
            # opposite ends of the two enclosures bound the change from above
            ck.check("Phi(F_n,F_{n-1})/F_n^2 - C_g log F_n converges (successive change < 10^-6)",
                     max(abs(diff_hi - prev[0]), abs(diff_lo - prev[1])) < F(1, 10 ** 6), n)
        prev = (diff_lo, diff_hi)
        if n % 10 == 0:
            table.append({"n": n, "F_n": p, "Phi(F_n,F_{n-1})": Ph,
                          "ratio Phi/(F_n^2 log F_n) (10 decimals, lower)": decimal_floor(ratio_lo, 10),
                          "Phi/F_n^2 - C_g log F_n (10 decimals, lower)": decimal_floor(diff_lo, 10)})
    ck.record("Fibonacci limit data", table)

    # rem:fib-second-order and the explicit Lipschitz step of thm:golden.
    # The numerator x(y-1) - y^2 of d Gamma/dx is linear in x and, for fixed x, its y-derivative
    # x - 2y is negative on the box; so its extremes over [3/2,2]^2 are at the corners.
    corners = [(F(a), F(b)) for a in (F(3, 2), 2) for b in (F(3, 2), 2)]
    nums = [x * (y - 1) - y * y for (x, y) in corners]
    ck.stated("d Gamma/dx numerator range on [3/2,2]^2", [min(nums), max(nums)], [F(-5, 2), F(-5, 4)])
    ck.check("denominator 2(x+y-1)^3 >= 16 on [3/2,2]^2", 2 * (F(3, 2) + F(3, 2) - 1) ** 3 >= 16)
    s5lo, s5hi = sqrt_bounds(5, 128)
    tlo, thi = (1 + s5lo) / 2, (1 + s5hi) / 2
    ck.check("5/(16 tau) < 1/5", F(5, 16) / tlo < F(1, 5))
    for n in range(4, min(N_FIB, 40) + 1):
        p, r = fib(n), fib(n - 1)
        ck.equal("Fibonacci terminal counts: U_* V_* = r(p - r) = F_{n-1} F_{n-2}",
                 path(p, r)[1][0] * path(p, r)[1][1], fib(n - 1) * fib(n - 2), n)
        # tau lies in [tlo, thi]: the left side is at most the larger of its values at the two
        # ends, and the right side is at least 5/(16 thi), so a pass proves the inequality.
        total = sum((Gamma(x, y) for (x, y) in states(p, r)), F(0))
        ck.check("Fibonacci Lipschitz bound: |sum Gamma - (n-3) tau^2/10| <= 5/(16 tau)",
                 max(abs(total - (n - 3) * tlo * tlo / 10), abs(total - (n - 3) * thi * thi / 10))
                 <= F(5, 16) / thi, n)
    l5lo, l5hi = log_bounds(F(5), 128)
    upper = (-3 * tlo * tlo / 10 + C_HI * l5hi / 2 + (1 - 2 / (thi ** 3)) / 4 + F(5, 16) / tlo)
    ck.check("c_F upper bound -3 tau^2/10 + C_g log sqrt5 + (1 - 2 tau^-3)/4 + 5/(16 tau) < -0.022", upper < F(-22, 1000))
    ck.record("c_F upper bound (10 decimals, rounded down)", decimal_floor(upper, 10))
    ck.check("1/8 - C_g log 2 > -0.2522 (lower end for c_F)", F(1, 8) - C_HI * L2_HI > F(-2522, 10000))
    # c_F = 2 sum_{k>=2} (Gamma(F_{k+1}/F_k, tau) - tau^2/10) - 3 tau^2/10 + C_g log sqrt5 + (1 - 2 tau^-3)/4.
    # Gamma(x, y) is decreasing in y on [3/2,2]^2 (d/dy numerator xy - y - x^2 < 0), so Gamma(x, tau)
    # lies between Gamma(x, thi) and Gamma(x, tlo); the tail k > 80 is at most
    # (5/32) sum_{k>80} tau^(2-2k) < 2^-100 in absolute value (tau^-158 < 2^-109).
    series_lo = series_hi = F(0)
    for k in range(2, 81):
        x = F(fib(k + 1), fib(k))
        series_lo += Gamma(x, thi) - thi * thi / 10
        series_hi += Gamma(x, tlo) - tlo * tlo / 10
    tail = F(1, 2 ** 100)
    # The tail bound, exactly: each term is at most (5/32)|F_{k+1}/F_k - tau| <= (5/32) tau^(2-2k)
    # (Lipschitz bound on [3/2,2]^2 and Binet), and sum_{k>80} tau^(2-2k) = tau^-160 / (1 - tau^-2);
    # with tau >= tlo this is at most the value at tlo.
    tail_bound = F(5, 32) * tlo ** -160 / (1 - tlo ** -2)
    ck.check("c_F series tail (k > 80) at most (5/32) sum tau^(2-2k) < 2^-100", tail_bound < tail)
    # |F_{k+1}/F_k - tau| = tau^-k / F_k (Binet) is at most tau^(2-2k) because F_k >= tau^(k-2);
    # checked as F_k >= thi^(k-2), which implies it since thi >= tau (equality at k = 2). For k > 80 the
    # bound F_k >= tau^(k-2) is the standard induction; this finite loop is only a sanity check.
    for k in range(2, 81):
        ck.check("F_k >= tau^(k-2) (as F_k >= tau_upper^(k-2))", fib(k) >= thi ** (k - 2), k)
    cF_lo = 2 * series_lo - 2 * tail - 3 * thi * thi / 10 + C_LO * l5lo / 2 + (1 - 2 / (tlo ** 3)) / 4
    cF_hi = 2 * series_hi + 2 * tail - 3 * tlo * tlo / 10 + C_HI * l5hi / 2 + (1 - 2 / (thi ** 3)) / 4
    # Open question in the text: is m(F_n) = Phi(F_n, F_{n-1})? Checked over all units.
    n_min = 28 if N_FIB >= 90 else 18
    for n in range(3, n_min + 1):
        p = fib(n)
        best = min(quadratic_form(p, r)[0] for r in range(1, p) if gcd(p, r) == 1)
        ck.equal("m(F_n) = Phi(F_n, F_{n-1})", best, quadratic_form(p, fib(n - 1))[0], n)
    ck.record("m(F_n) = Phi(F_n, F_{n-1}) checked for 3 <= n <=", n_min)
    ck.stated("c_F from the series, 9 decimals (lower, upper)",
              [decimal_floor(cF_lo, 9), decimal_ceil(cF_hi, 9)], ["-0.242324032", "-0.242324031"])
    ck.finish()


if __name__ == "__main__":
    main()
