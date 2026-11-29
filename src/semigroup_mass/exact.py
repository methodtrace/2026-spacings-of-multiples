"""Exact arithmetic helpers: rational interval bounds for logarithms and square roots,
the golden-ratio constant C_g = tau^2 / (10 log tau), deterministic decimal rendering of
rationals, and a small bivariate polynomial class with rational coefficients.

Nothing in this module uses floating point.
"""
from fractions import Fraction as F
from math import isqrt

__all__ = [
    "F", "log_bounds", "sqrt_bounds", "golden_constant_bounds", "tau_bounds",
    "decimal_floor", "decimal_ceil", "Poly", "T", "Z",
]


def _round_down(x, bits):
    s = 1 << bits
    return F((x.numerator * s) // x.denominator, s)


def _round_up(x, bits):
    s = 1 << bits
    return F(-((-x.numerator * s) // x.denominator), s)


def _artanh_bounds(z, bits):
    """Rational lower and upper bounds for artanh(z), 0 <= z <= 1/3.

    The series sum_{j>=0} z^(2j+1)/(2j+1) has nonnegative terms; after J terms the
    remainder is at most z^(2J+1) / ((2J+1)(1-z^2)).
    """
    if z == 0:
        return F(0), F(0)
    assert 0 < z <= F(1, 3)
    terms = bits // 3 + 4  # 9^(-J) < 2^(-bits)
    z2 = z * z
    power = z
    total = F(0)
    for j in range(terms):
        total += power / (2 * j + 1)
        power *= z2
    tail = power / ((2 * terms + 1) * (1 - z2))
    return total, total + tail


_LOG2_CACHE = {}


def _log2_bounds(bits):
    if bits not in _LOG2_CACHE:
        lo, hi = _artanh_bounds(F(1, 3), bits + 8)
        _LOG2_CACHE[bits] = (_round_down(2 * lo, bits + 8), _round_up(2 * hi, bits + 8))
    return _LOG2_CACHE[bits]


def log_bounds(x, bits=96):
    """Rationals (lo, hi) with lo <= log(x) <= hi and hi - lo of order 2^-bits."""
    x = F(x)
    assert x > 0
    if x == 1:
        return F(0), F(0)
    if x < 1:
        lo, hi = log_bounds(1 / x, bits)
        return -hi, -lo
    k = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / F(2) ** k
    if y < 1:
        k -= 1
        y *= 2
    elif y >= 2:
        k += 1
        y /= 2
    assert 1 <= y < 2
    zlo, zhi = _artanh_bounds((y - 1) / (y + 1), bits + 8)
    l2lo, l2hi = _log2_bounds(bits)
    lo = k * l2lo + 2 * zlo
    hi = k * l2hi + 2 * zhi
    return _round_down(lo, bits + 4), _round_up(hi, bits + 4)


def sqrt_bounds(n, bits=96):
    """Rational bounds lo <= sqrt(n) <= hi for a nonnegative integer n."""
    r = isqrt(n << (2 * bits))
    lo = F(r, 1 << bits)
    hi = lo if r * r == (n << (2 * bits)) else F(r + 1, 1 << bits)
    return lo, hi


def tau_bounds(bits=96):
    """Bounds for the golden ratio tau = (1 + sqrt 5) / 2."""
    s_lo, s_hi = sqrt_bounds(5, bits)
    return (1 + s_lo) / 2, (1 + s_hi) / 2


def golden_constant_bounds(bits=96):
    """Bounds for C_g = (3 + sqrt 5) / (20 log tau) = tau^2 / (10 log tau)."""
    s_lo, s_hi = sqrt_bounds(5, bits)
    t_lo, t_hi = (1 + s_lo) / 2, (1 + s_hi) / 2
    lt_lo = log_bounds(t_lo, bits)[0]
    lt_hi = log_bounds(t_hi, bits)[1]
    return (3 + s_lo) / (20 * lt_hi), (3 + s_hi) / (20 * lt_lo)


def decimal_floor(x, digits):
    """Render floor(x * 10^digits) / 10^digits as a decimal string."""
    x = F(x)
    scaled = (x.numerator * 10 ** digits) // x.denominator
    sign = "-" if scaled < 0 else ""
    scaled = abs(scaled)
    whole, frac = divmod(scaled, 10 ** digits)
    if digits == 0:
        return sign + str(whole)
    return "%s%d.%0*d" % (sign, whole, digits, frac)


def decimal_ceil(x, digits):
    return decimal_floor(F(-((-F(x).numerator * 10 ** digits) // F(x).denominator), 10 ** digits), digits)


class Poly:
    """Bivariate polynomial with Fraction coefficients, stored as {(i, j): c}."""

    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        self.c = {}
        if coeffs:
            for key in coeffs:
                value = F(coeffs[key])
                if value:
                    self.c[key] = value

    @staticmethod
    def const(value):
        return Poly({(0, 0): value})

    @staticmethod
    def _lift(other):
        return other if isinstance(other, Poly) else Poly.const(other)

    def __add__(self, other):
        other = Poly._lift(other)
        out = dict(self.c)
        for key in other.c:
            out[key] = out.get(key, F(0)) + other.c[key]
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -self.c[key] for key in self.c})

    def __sub__(self, other):
        return self + (-Poly._lift(other))

    def __rsub__(self, other):
        return Poly._lift(other) + (-self)

    def __mul__(self, other):
        other = Poly._lift(other)
        out = {}
        for (i, j) in self.c:
            a = self.c[(i, j)]
            for (k, l) in other.c:
                key = (i + k, j + l)
                out[key] = out.get(key, F(0)) + a * other.c[(k, l)]
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        assert not isinstance(scalar, Poly)
        return self * (F(1) / F(scalar))

    def __pow__(self, n):
        out = Poly.const(1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, other):
        other = Poly._lift(other)
        return (self - other).c == {}

    def __hash__(self):
        return hash(tuple(sorted(self.c)))

    def degree(self, axis):
        return max((key[axis] for key in self.c), default=0)

    def evaluate(self, x, y=0):
        total = F(0)
        for (i, j) in self.c:
            total += self.c[(i, j)] * F(x) ** i * F(y) ** j
        return total

    def substitute(self, first, second):
        """Compose: replace the first variable by `first` and the second by `second`."""
        out = Poly()
        for (i, j) in sorted(self.c):
            out = out + self.c[(i, j)] * Poly._lift(first) ** i * Poly._lift(second) ** j
        return out

    def derivative(self, axis):
        out = {}
        for (i, j) in self.c:
            e = (i, j)[axis]
            if e:
                key = (i - 1, j) if axis == 0 else (i, j - 1)
                out[key] = e * self.c[(i, j)]
        return Poly(out)

    def univariate(self):
        """Coefficient list [c0, c1, ...] of a polynomial in the first variable only."""
        assert all(j == 0 for (_, j) in self.c)
        n = self.degree(0)
        return [self.c.get((i, 0), F(0)) for i in range(n + 1)]


T = Poly({(1, 0): 1})
Z = Poly({(0, 1): 1})
