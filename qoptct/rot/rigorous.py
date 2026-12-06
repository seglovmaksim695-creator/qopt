# SPDX-License-Identifier: Apache-2.0
"""Rigorous real arithmetic for the PROVED-WITHIN-EPS status (qoptct.rot.epsilon, qoptct.rot.synth).

No floating point is used anywhere: numbers are Python Fractions / integers, and every non-rational quantity
(pi, sqrt 2, cos, sin, square roots) is ENCLOSED in an interval [lo, hi] of Fractions that provably contains it.
Rounding is always outward (lower ends rounded down, upper ends rounded up) to dyadic numbers with PREC bits after
the binary point, so the size of the numbers stays bounded.

    PI_LO < pi < PI_HI          (60 decimals of pi, a published constant; tests compare with mpmath at 1000 bits
                                 and with qoptct.dyadic.circuit's own high-precision pi)
    ang_abs_upper(A)            upper bound of |A| for an exact angle A (atoms pi and rad only)
    cos_sin(lo, hi)             intervals enclosing cos x and sin x for every x in [lo, hi]
    sqrt_lo(x), sqrt_hi(x)      floor / ceiling of sqrt(x) on the dyadic grid (x >= 0 a Fraction)
"""
from fractions import Fraction
from math import isqrt

__all__ = ['PI_LO', 'PI_HI', 'PREC', 'down', 'up', 'ang_interval', 'ang_abs_upper', 'cos_sin', 'sqrt_lo',
           'sqrt_hi', 'SQRT2_LO', 'SQRT2_HI', 'NotNumeric', 'fmt_up']

PREC = 300          # bits after the binary point for outward rounding (2^-300 ~ 5e-91)

_PI60 = '3141592653589793238462643383279502884197169399375105820974944'     # pi * 10^60, truncated (next digit 5)
PI_LO = Fraction(int(_PI60), 10 ** 60)
PI_HI = PI_LO + Fraction(1, 10 ** 60)


class NotNumeric(ValueError):
    """The angle contains a parameter or an opaque atom: it has no single numeric value."""


def down(x, prec=PREC):
    """largest k / 2^prec <= x"""
    x = Fraction(x)
    return Fraction((x.numerator << prec) // x.denominator, 1 << prec)


def up(x, prec=PREC):
    """smallest k / 2^prec >= x"""
    x = Fraction(x)
    return Fraction(-((-x.numerator << prec) // x.denominator), 1 << prec)


def ang_interval(A):
    """Exact angle (qoptct.rot.angle.Ang with atoms 'pi' and 'rad' only) -> (lo, hi) Fractions with lo <= A <= hi.
    A = r*pi + s is linear in pi, so its extremes over [PI_LO, PI_HI] are at the two ends."""
    bad = [k for k in A.c if k not in ('pi', 'rad')]
    if bad:
        raise NotNumeric('angle %r has non-numeric atoms %s' % (A, bad))
    r = A.c.get('pi', Fraction(0))
    s = A.c.get('rad', Fraction(0))
    a, b = r * PI_LO + s, r * PI_HI + s
    return (a, b) if a <= b else (b, a)


def ang_abs_upper(A):
    lo, hi = ang_interval(A)
    return max(abs(lo), abs(hi))


def sqrt_lo(x, prec=PREC):
    """a dyadic number <= sqrt(x)  (x >= 0 rational)"""
    x = Fraction(x)
    if x < 0:
        raise ValueError('sqrt of a negative number')
    return Fraction(isqrt((x.numerator << (2 * prec)) // x.denominator), 1 << prec)


def sqrt_hi(x, prec=PREC):
    """a dyadic number >= sqrt(x)  (x >= 0 rational)"""
    x = Fraction(x)
    if x < 0:
        raise ValueError('sqrt of a negative number')
    n = -((-x.numerator << (2 * prec)) // x.denominator)        # ceil(x * 4^prec)
    s = isqrt(n)
    if s * s < n:
        s += 1
    return Fraction(s, 1 << prec)


SQRT2_LO, SQRT2_HI = sqrt_lo(2), sqrt_hi(2)


def _series(Y, P, odd):
    """Enclosure of sum_j (-1)^j y^(2j+odd) / (2j+odd)!  for y = Y / 2^P, |y| <= 4, including the Lagrange remainder
    |y|^n / n! of the first omitted term (|derivatives of cos, sin| <= 1).  -> (lo, hi)"""
    lo = hi = Fraction(0)
    n = odd
    num = Y ** n
    fact = 1 if n == 0 else 1
    while True:
        den = (1 << (P * n)) * fact                 # term = num / den, exact
        t_lo = Fraction((num << PREC) // den, 1 << PREC)
        t_hi = Fraction(-((-num << PREC) // den), 1 << PREC)
        if n > 2 and (abs(num) << (PREC + 8)) < den:        # exact test: |term| < 2^-(PREC+8)
            # remainder: |y|^n / n! <= |t| (bounded by t_hi rounded up) -> add +- that
            rem = max(abs(t_lo), abs(t_hi)) + Fraction(1, 1 << PREC)
            return lo - rem, hi + rem
        sign = 1 if ((n - odd) // 2) % 2 == 0 else -1
        if sign > 0:
            lo, hi = lo + t_lo, hi + t_hi
        else:
            lo, hi = lo - t_hi, hi - t_lo
        num *= Y * Y
        fact *= (n + 1) * (n + 2)
        n += 2


def cos_sin(lo, hi):
    """-> ((cos_lo, cos_hi), (sin_lo, sin_hi)) enclosing cos x and sin x for every real x in [lo, hi] (Fractions)."""
    lo, hi = Fraction(lo), Fraction(hi)
    if lo > hi:
        raise ValueError('empty interval')
    m = down((lo + hi) / 2)
    rad = max(hi - m, m - lo)
    k = round(float(m) / 6.283185307179586)        # any integer is correct; this one keeps |y| small
    if k >= 0:
        ylo, yhi = m - 2 * k * PI_HI, m - 2 * k * PI_LO
    else:
        ylo, yhi = m - 2 * k * PI_LO, m - 2 * k * PI_HI
    y = down((ylo + yhi) / 2)
    rad = up(rad + max(yhi - y, y - ylo))
    if abs(y) > 4:
        raise ValueError('argument reduction failed')
    Y, P = y.numerator * ((1 << PREC) // y.denominator), PREC       # y = Y / 2^PREC exactly (y dyadic)
    assert Fraction(Y, 1 << P) == y
    c = _series(Y, P, 0)
    s = _series(Y, P, 1)
    clamp = lambda a, b: (max(a - rad, Fraction(-1)), min(b + rad, Fraction(1)))   # |d/dx| <= 1
    return clamp(*c), clamp(*s)


def fmt_up(x, digits=3):
    """Decimal text that is >= x (x >= 0 rational), `digits` significant digits, e.g. '2.23e-15'."""
    x = Fraction(x)
    if x <= 0:
        return '0'
    e = len(str(x.numerator // x.denominator)) - 1 if x >= 1 else -len(str(x.denominator // x.numerator))
    while Fraction(10) ** e > x:
        e -= 1
    while Fraction(10) ** (e + 1) <= x:
        e += 1
    q = x / Fraction(10) ** (e - digits + 1)
    m = -((-q.numerator) // q.denominator)          # ceil
    s = str(m)
    if len(s) > digits:             # rolled over to 10^digits: the same number, one exponent higher
        e += 1
        s = s[:digits]
    return '%s.%se%d' % (s[0], s[1:], e) if digits > 1 else '%se%d' % (s, e)
