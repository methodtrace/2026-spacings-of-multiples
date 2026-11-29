#!/usr/bin/env python3
"""Independent verification of the mixed-stencil certificate (thm:penalty, app:penalty).

Shares no polynomial code with verify.py. It
  (1) derives the cleared polynomial from the six logarithm arguments of the stencil
      (1+t, 1/t three times, (1-t)/t, 1/z, 1+z three times, 2+z) and the rational majorant
      f(u) = (12u(u+1)+1)/(6u(u+1)(2u+1)) of log(1+1/u), with its own polynomial arithmetic;
  (2) checks at a 12 x 12 grid of rational points that this polynomial divided by
      120000 D (1+tz)^2 equals, exactly,
        Gamma(s_-) + 3 Gamma(s) + Gamma(s_+) - 1/100 - (kappa/2) sum_w w (f(x_w) + f(y_w))
      for the states s_- = sigma_f^{-1}(x, y), s = (x, y), s_+ = sigma_n(x, y), x = 1/t, y = 1 + z,
      kappa = 5441/10000 (a bidegree (8, 8) polynomial is fixed by a 9 x 9 grid);
  (3) converts to the Bernstein basis on the 16 boxes by binomial expansion and degree elevation
      and checks that all 1296 coefficients are positive.
"""
import os
import sys
from math import comb
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import Checker

KAPPA = F(5441, 10000)


def padd(a, b):
    out = dict(a)
    for k in b:
        out[k] = out.get(k, F(0)) + b[k]
    return {k: out[k] for k in out if out[k]}


def pmul(a, b):
    out = {}
    for (i, j) in a:
        for (k, l) in b:
            key = (i + k, j + l)
            out[key] = out.get(key, F(0)) + a[(i, j)] * b[(k, l)]
    return {k: out[k] for k in out if out[k]}


def pscale(a, c):
    return {k: a[k] * c for k in a if a[k] * c}


def const(c):
    return {(0, 0): F(c)} if c else {}


def lin(c0, ct=0, cz=0):
    out = {}
    if c0:
        out[(0, 0)] = F(c0)
    if ct:
        out[(1, 0)] = F(ct)
    if cz:
        out[(0, 1)] = F(cz)
    return out


def prod(factors_list):
    out = const(1)
    for x in factors_list:
        out = pmul(out, x)
    return out


def peval(a, t, z):
    return sum((a[(i, j)] * t ** i * z ** j for (i, j) in a), F(0))


def derive():
    t, z, one = lin(0, 1), lin(0, 0, 1), const(1)
    factors = [lin(1, 1), lin(2, 1), lin(3, 2), lin(1, -1), lin(2, -1),
               lin(1, 0, 1), lin(2, 0, 1), lin(3, 0, 2), lin(3, 0, 1), lin(5, 0, 2)]
    D = prod(factors)
    # u = numerator / divisor; f(u) = divisor (12 num (num + div) + div^2) / (6 num (num + div)(2 num + div))
    cases = [(lin(1, 1), one, 1, [0, 1, 2]),        # u = 1 + t
             (one, t, 3, [0, 1]),                   # u = 1/t (three times)
             (lin(1, -1), t, 1, [3, 4]),            # u = (1 - t)/t
             (one, z, 1, [5, 6]),                   # u = 1/z
             (lin(1, 0, 1), one, 3, [5, 6, 7]),     # u = 1 + z (three times)
             (lin(2, 0, 1), one, 1, [6, 8, 9])]     # u = 2 + z
    log_num = {}
    for num, div, w, idx in cases:
        nd = padd(num, div)
        denom = pmul(pmul(num, nd), padd(pscale(num, 2), div))
        assert denom == prod([factors[i] for i in idx])
        fnum = pmul(div, padd(pscale(pmul(num, nd), 12), pmul(div, div)))
        rest = prod([factors[i] for i in range(10) if i not in idx])
        log_num = padd(log_num, pscale(pmul(fnum, rest), w))
    tz1 = padd(one, pmul(t, z))
    sq = pmul(tz1, tz1)
    # t^2 times [Gamma(s_-) + 3 Gamma(s) + Gamma(s_+)] * 4 (1 + tz)^2, rederived by hand from the states
    zp1 = padd(z, one)
    act = padd(padd(padd(pmul(pmul(lin(1, 1), lin(1, 1)), pmul(z, z)), const(5)),
                    pscale(pmul(pmul(t, t), pmul(zp1, zp1)), 4)),
               padd(lin(0, -2), padd(pscale(pmul(pmul(t, t), zp1), 2), pscale(pmul(t, t), 2))))
    return padd(padd(pscale(pmul(D, act), 30000), pscale(pmul(D, sq), -1200)), pscale(pmul(sq, log_num), -5441)), D


def gamma(x, y):
    return (x * x + y * y) / (4 * (x + y - 1) ** 2)


def fmaj(u):
    return (12 * u * (u + 1) + 1) / (6 * u * (u + 1) * (2 * u + 1))


def lower_bound_from_definitions(t, z):
    x, y = 1 / t, 1 + z
    states = [(1 + 1 / x, 1 / (y - 1)), (x, y), (x - 1, y + 1)]
    w = [1, 3, 1]
    g = sum(wi * gamma(a, b) for wi, (a, b) in zip(w, states))
    lam = sum(wi * (fmaj(a) + fmaj(b)) for wi, (a, b) in zip(w, states))
    return g - F(1, 100) - KAPPA / 2 * lam


def bernstein(poly, box):
    x0, x1, y0, y1 = box
    n = max(i for (i, _) in poly)
    m = max(j for (_, j) in poly)
    local = {}
    for (i, j) in poly:
        for a in range(i + 1):
            for b in range(j + 1):
                v = poly[(i, j)] * comb(i, a) * x0 ** (i - a) * (x1 - x0) ** a * comb(j, b) * y0 ** (j - b) * (y1 - y0) ** b
                local[(a, b)] = local.get((a, b), F(0)) + v
    out = []
    for k in range(n + 1):
        for l in range(m + 1):
            out.append(sum((local[(a, b)] * F(comb(k, a), comb(n, a)) * F(comb(l, b), comb(m, b))
                            for (a, b) in local if a <= k and b <= l), F(0)))
    return out


def main():
    ck = Checker("certificate_mixed_stencil_independent",
                 "Independent derivation and Bernstein check of the mixed stencil margin", {"grid_points": "12 x 12"})
    poly, D = derive()
    ck.stated("bidegree", [max(i for (i, _) in poly), max(j for (_, j) in poly)], [8, 8])
    for i in range(1, 13):
        for j in range(1, 13):
            t, z = F(i, 25), F(j, 13)
            lhs = peval(poly, t, z) / (120000 * peval(D, t, z) * (1 + t * z) ** 2)
            ck.equal("cleared polynomial = stencil lower bound from the definitions", lhs, lower_bound_from_definitions(t, z), (t, z))
    allc = []
    for i in range(4):
        for j in range(4):
            box = (F(i, 8), F(i + 1, 8), F(j, 4), F(j + 1, 4))
            co = bernstein(poly, box)
            allc.extend(co)
            ck.check("all 81 Bernstein coefficients positive on the box", len(co) == 81 and min(co) > 0, box)
    ck.stated("coefficients checked", len(allc), 1296)
    ck.stated("least coefficient", min(allc), F(89018097, 32768))
    ck.finish()


if __name__ == "__main__":
    main()
