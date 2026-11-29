#!/usr/bin/env python3
"""Computer-assisted step of thm:penalty (app:penalty, mixed stencil S_FN > 1/100).

Builds the polynomial
    P = 30000 D n - 1200 D (1 + tz)^2 - 5441 (1 + tz)^2 (a_N D_z + b_N D_t)
exactly as displayed in the appendix (t = 1/x in [0, 1/2], z = y - 1 in [0, 1]), splits the
rectangle into the 16 boxes [i/8, (i+1)/8] x [j/4, (j+1)/4], and computes on each box the 81
tensor Bernstein coefficients of degree (8, 8) in exact rational arithmetic. All 1296
coefficients positive proves P > 0 on the rectangle.
"""
import os
import sys
from math import comb
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, os.pardir, "src"))

from semigroup_mass.report import Checker
from semigroup_mass.exact import Poly, T, Z


def product(factors):
    out = Poly.const(1)
    for f in factors:
        out = out * f
    return out


def paper_polynomial():
    tf = [1 + T, 2 + T, 3 + 2 * T, 1 - T, 2 - T]
    zf = [1 + Z, 2 + Z, 3 + 2 * Z, 3 + Z, 5 + 2 * Z]
    Dt, Dz = product(tf), product(zf)
    # a(t) = 4t + (1+3t)/(1+t) + (1+24t)/(2+t) + 8/(3+2t) + t/(1-t) + 8t/(2-t)
    aN = 4 * T * Dt
    for k, num in enumerate([1 + 3 * T, 1 + 24 * T, Poly.const(8), T, 8 * T]):
        aN = aN + num * product(tf[:k] + tf[k + 1:])
    # b(z) = z + (z+3)/(1+z) + (8z+4)/(2+z) + 24/(3+2z) + 1/(3+z) + 8/(5+2z)
    bN = Z * Dz
    for k, num in enumerate([Z + 3, 8 * Z + 4, Poly.const(24), Poly.const(1), Poly.const(8)]):
        bN = bN + num * product(zf[:k] + zf[k + 1:])
    n = Z * Z + 5 + 2 * T * (Z * Z - 1) + T * T * (5 * Z * Z + 10 * Z + 8)
    D = Dt * Dz
    return 30000 * D * n - 1200 * D * (1 + T * Z) ** 2 - 5441 * (1 + T * Z) ** 2 * (aN * Dz + bN * Dt)


def bernstein(poly, box):
    x0, x1, y0, y1 = box
    local = poly.substitute(x0 + (x1 - x0) * T, y0 + (y1 - y0) * Z)
    n, m = poly.degree(0), poly.degree(1)
    out = []
    for k in range(n + 1):
        for l in range(m + 1):
            out.append(sum((local.c[(i, j)] * F(comb(k, i), comb(n, i)) * F(comb(l, j), comb(m, j))
                            for (i, j) in sorted(local.c) if i <= k and j <= l), F(0)))
    return out


def main():
    ck = Checker("certificate_mixed_stencil", "Bernstein certificate for the mixed stencil margin 1/100 (thm:penalty)",
                 {"boxes": "16 = 4 x 4", "degree": "(8, 8)"})
    poly = paper_polynomial()
    ck.stated("degree of P in t and z", [poly.degree(0), poly.degree(1)], [8, 8])
    table = []
    allc = []
    for i in range(4):
        for j in range(4):
            box = (F(i, 8), F(i + 1, 8), F(j, 4), F(j + 1, 4))
            co = bernstein(poly, box)
            allc.extend(co)
            ck.equal("81 coefficients per box", len(co), 81, box)
            for c in co:
                ck.check("Bernstein coefficient positive", c > 0, box)
            table.append({"box": [str(b) for b in box], "least coefficient": min(co)})
    ck.stated("number of coefficients", len(allc), 1296)
    ck.stated("least coefficient", min(allc), F(89018097, 32768))
    ck.record("least coefficient per box", table)
    ck.finish()


if __name__ == "__main__":
    main()
