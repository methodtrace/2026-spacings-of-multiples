"""The subtractive Euclidean path and the exact action formula (Proposition prop:action).

For a unit r modulo p >= 2 start with lengths and counts (A, B, U, V) = (r, p - r, 1, 1),
interchanging (A, U) with (B, V) if A < B. While (A, B) != (1, 1) the quadruple is a step
of the path with state (x, y) = (A/B, (U+V)/V); the step replaces (A, U) by (A - B, U + V) and
interchanges the pairs if then A < B. A step is a no-flip when x >= 2.

    Phi(p, r) / p^2 = sum_j Gamma(x_j, y_j) + (p^2 + p - U_* V_* - r(p - r)) / (4 p^2),
    Gamma(x, y) = (x^2 + y^2) / (4 (x + y - 1)^2),
    sum_j Lambda(x_j, y_j) = log(p/2),  Lambda = (log(1 + 1/x) + log(1 + 1/y)) / 2.
"""
from fractions import Fraction as F

from .exact import log_bounds


def path(p, r):
    """Steps (A, B, U, V) of the path of the unit r modulo p, and the terminal counts."""
    A, B, U, V = r, p - r, 1, 1
    if A < B:
        A, B, U, V = B, A, V, U
    stages = []
    while (A, B) != (1, 1):
        assert A > B >= 1 and A * V + B * U == p
        stages.append((A, B, U, V))
        A, U = A - B, U + V
        if A < B:
            A, B, U, V = B, A, V, U
    assert U + V == p
    return stages, (U, V)


def states(p, r):
    st, _ = path(p, r)
    return [(F(A, B), F(U + V, V)) for (A, B, U, V) in st]


def Gamma(x, y):
    return (x * x + y * y) / (4 * (x + y - 1) ** 2)


def boundary_term(p, r, terminal):
    U, V = terminal
    return F(p * p + p - U * V - r * (p - r), 4 * p * p)


def Phi_action(p, r):
    """Phi(p, r) from the action identity (exact rational evaluation)."""
    st, term = path(p, r)
    total = sum((Gamma(F(A, B), F(U + V, V)) for (A, B, U, V) in st), F(0))
    value = (total + boundary_term(p, r, term)) * p * p
    assert value.denominator == 1
    return value.numerator


def Phi_grouped(p, r):
    """Phi(p, r) by summing the integer action over whole quotient blocks of the path
    (the same subtractive path, grouped by quotient; the averaged form of the identity
    with the reversed path). Gives (Phi, digit_sum)."""
    A, B = r, p - r
    U, V = 1, 1
    if A < B:
        A, B, U, V = B, A, V, U
    num, nst = 0, 0
    while A != B:
        assert A > B >= 1 and A * V + B * U == p
        q = (A - 1) // B
        lf = q * (q - 1) // 2
        ls = q * (q - 1) * (2 * q - 1) // 6
        uf = q * (q + 1) // 2
        us = q * (q + 1) * (2 * q + 1) // 6
        num += (V * V * (q * A * A - 2 * A * B * lf + B * B * ls)
                + B * B * (q * U * U + 2 * U * V * uf + V * V * us))
        nst += q
        A, U = A - q * B, U + q * V
        if A < B:
            A, B, U, V = B, A, V, U
    assert A == B == 1 and U + V == p
    num += p * p + p - U * V - r * (p - r)
    assert num % 4 == 0
    return num // 4, nst + 2


def lambda_product_identity(p, r):
    """sum_j Lambda = log(p/2), checked exactly as prod_j (1+1/x_j)(1+1/y_j) = (p/2)^2."""
    prod = F(1)
    for (x, y) in states(p, r):
        prod *= (1 + 1 / x) * (1 + 1 / y)
    return prod == F(p * p, 4)


def no_flip_count(p, r):
    return sum(1 for (x, _) in states(p, r) if x >= 2)


def f_majorant(u):
    """Rational majorant f(u) > log(1 + 1/u) for u >= 1 (Appendix, rational majorant)."""
    u = F(u)
    return (12 * u * (u + 1) + 1) / (6 * u * (u + 1) * (2 * u + 1))


class GoldenResidual:
    """Interval evaluation of the residual rho = Gamma - C_g Lambda at rational states."""

    def __init__(self, c_bounds, bits=96):
        self.c_lo, self.c_hi = c_bounds
        self.bits = bits

    def Lambda_bounds(self, x, y):
        a = log_bounds(1 + 1 / F(x), self.bits)
        b = log_bounds(1 + 1 / F(y), self.bits)
        return (a[0] + b[0]) / 2, (a[1] + b[1]) / 2

    def rho_bounds(self, x, y):
        g = Gamma(F(x), F(y))
        lam_lo, lam_hi = self.Lambda_bounds(x, y)
        assert lam_lo >= 0
        return g - self.c_hi * lam_hi, g - self.c_lo * lam_lo
