# SPDX-License-Identifier: Apache-2.0
"""Exact angles for qoptct.rot (prototype, branch r1-rot).

An angle is an exact Q-linear form over ATOMS:
    'pi'        the number pi (coefficient = rational multiple of pi);
    'rad'       one radian (exact rational value of a float literal: Fraction(float) is exact);
    'p:<name>'  a circuit parameter (Qiskit Parameter / ParameterVectorElement);
    'o:<expr>'  an opaque non-linear parameter expression (treated as an independent symbol).
Soundness: two equal forms are equal for every value of the parameters (formal identity).  Because pi is irrational,
'pi' and 'rad' never cancel each other, so treating them as independent atoms loses nothing for numbers.
Float literals: by default a float within 32 ulp of pi*p/2^k (|p| <= 2^20) is READ as that dyadic angle (the rule of
qoptct.dyadic.circuit.recognise_float); the reading is recorded in `rec` (count, largest deviation).  With
snap=False every float stays an exact 'rad' value.  No rational is ever guessed from a float otherwise.
"""
from fractions import Fraction

__all__ = ['Ang', 'from_float', 'from_qiskit_param', 'from_sympy', 'ZERO']


class Ang:
    __slots__ = ('c',)

    def __init__(self, c=None):
        self.c = {k: Fraction(v) for k, v in (c or {}).items() if v}

    @staticmethod
    def pi(r):
        return Ang({'pi': Fraction(r)})

    def __add__(self, o):
        d = dict(self.c)
        for k, v in o.c.items():
            d[k] = d.get(k, 0) + v
        return Ang(d)

    def __neg__(self):
        return Ang({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def scale(self, f):
        f = Fraction(f)
        return Ang({k: v * f for k, v in self.c.items()})

    def __eq__(self, o):
        return isinstance(o, Ang) and self.c == o.c

    def __hash__(self):
        return hash(tuple(sorted(self.c.items())))

    def __repr__(self):
        if not self.c:
            return '0'
        return ' + '.join('%s*%s' % (v, k) for k, v in sorted(self.c.items()))

    def mod(self, m):
        """Reduce the pi coefficient modulo m (m=2: phase on an integer-valued function)."""
        d = dict(self.c)
        if 'pi' in d:
            d['pi'] = d['pi'] % m
        return Ang(d)

    def is_zero_phase(self):
        """exp(i * self * k) == 1 for every integer k and every parameter value (formal: self == 0 mod 2 pi)."""
        return not self.mod(2).c

    def only_pi(self):
        return set(self.c) <= {'pi'}

    def pi_coef(self):
        return self.c.get('pi', Fraction(0))

    def pi_split(self):
        """-> (d, s): the pi coefficient r mod 2 written as r = d + s (mod 2) with d dyadic and s of odd denominator,
        both in [0, 2).  The decomposition is unique (Q/2Z is the direct sum of its 2-primary part and its odd part:
        r/2 = u + v mod 1 with u in Z[1/2]/Z and v of odd denominator, by the Chinese remainder theorem).  Since
        exp(i pi r [P]) = exp(i pi d [P]) exp(i pi s [P]) for integer [P], the split is exact for phases."""
        r = self.pi_coef() % 2
        x = r / 2
        num, den = x.numerator, x.denominator
        a = (den & -den).bit_length() - 1
        m = den >> a
        if m == 1:
            return r, Fraction(0)
        if a == 0:
            return Fraction(0), r
        U = num * pow(m, -1, 1 << a) % (1 << a)
        V = num * pow(1 << a, -1, m) % m
        d = Fraction(2 * U, 1 << a) % 2
        s = Fraction(2 * V, m) % 2
        assert (d + s - r) % 2 == 0, (r, d, s)
        return d, s

    def split_dyadic(self, kmax):
        """-> (r, rest): r = the dyadic part of the pi coefficient (mod 2) if its denominator is <= 2^kmax (else 0),
        rest = the remaining form (its pi coefficient = the odd-denominator part, or everything if r = 0)."""
        d, s = self.pi_split()
        rest = dict(self.c)
        rest.pop('pi', None)
        if d.denominator <= (1 << kmax):
            if s:
                rest['pi'] = s
            return d, Ang(rest)
        r = self.pi_coef() % 2
        if r:
            rest['pi'] = r
        return Fraction(0), Ang(rest)

    def is_clifford(self):
        """multiple of pi/2 (as a phase angle)."""
        return self.only_pi() and (self.pi_coef() * 2).denominator == 1

    def is_t_like(self):
        return self.only_pi() and (self.pi_coef() * 4).denominator == 1 and not self.is_clifford()

    def value(self, env=None):
        """float value; env maps 'p:<name>' / 'o:<expr>' atoms to floats."""
        import math
        s = 0.0
        for k, v in self.c.items():
            if k == 'pi':
                s += float(v) * math.pi
            elif k == 'rad':
                s += float(v)
            else:
                s += float(v) * float(env[k])
        return s

    def atoms(self):
        return set(self.c)


ZERO = Ang()


def from_float(x, snap=True, rec=None):
    x = float(x)
    if x == 0.0:
        return Ang()
    if snap:
        from qoptct.dyadic.circuit import recognise_float, NotDyadic
        try:
            return Ang.pi(recognise_float(x, rec))
        except NotDyadic:
            pass
    if rec is not None:
        rec['n_rad'] = rec.get('n_rad', 0) + 1
    return Ang({'rad': Fraction(x)})


def _num(v, snap, rec):
    """sympy number -> Ang (exact: Rational, Rational*pi, Float)."""
    import sympy
    if v == 0:
        return Ang()
    if isinstance(v, sympy.Rational):
        return Ang({'rad': Fraction(int(v.p), int(v.q))})
    if isinstance(v, sympy.Float):
        return from_float(float(v), snap, rec)
    q = v / sympy.pi
    if isinstance(q, sympy.Rational):
        return Ang.pi(Fraction(int(q.p), int(q.q)))
    if isinstance(v, sympy.Add):
        out = Ang()
        for a in v.args:
            out = out + _num(a, snap, rec)
        return out
    raise ValueError('unsupported numeric constant %r' % (v,))


def from_qiskit_param(p, snap=True, rec=None):
    """Qiskit gate parameter (float or ParameterExpression) -> Ang.  Linear expressions with exact or float
    coefficients become linear forms; anything else becomes one opaque atom."""
    try:
        from qiskit.circuit import ParameterExpression
    except ImportError:          # pragma: no cover
        ParameterExpression = ()
    if not isinstance(p, ParameterExpression):
        return from_float(p, snap, rec)
    if not p.parameters:
        return from_float(float(p), snap, rec)
    import sympy
    return from_sympy(sympy.expand(p.sympify()), snap, rec)


def from_sympy(e, snap=True, rec=None):
    """Expanded sympy expression (symbols = parameters) -> Ang; linear parts exact, anything else one opaque atom."""
    import sympy
    if not e.free_symbols:
        try:
            return _num(e, snap, rec)
        except ValueError:
            # FIX2 (AUD2 H3): a constant that is not rational + rational*pi (1/pi, sin(pi/4), tan(pi/8), sqrt(pi))
            # is refused; sympy.Poly would take 1/pi or sqrt(2) as a variable and keep only the constant term.
            from .circuit import Unsupported
            raise Unsupported('angle constant %s is not a rational multiple of pi plus a rational number' % e) \
                from None
    syms = sorted(e.free_symbols, key=str)
    try:
        poly = sympy.Poly(e, *syms)
        linear = poly.total_degree() <= 1
    except sympy.PolynomialError:
        linear = False
    if linear:
        out = Ang()
        try:
            for s in syms:
                k = poly.coeff_monomial(s)
                if isinstance(k, sympy.Rational):
                    out = out + Ang({'p:' + str(s): Fraction(int(k.p), int(k.q))})
                elif isinstance(k, sympy.Float):
                    out = out + Ang({'p:' + str(s): Fraction(float(k))})
                else:
                    raise ValueError('coefficient')
            return out + _num(poly.coeff_monomial(1), snap, rec)
        except ValueError:
            pass
    if rec is not None:
        rec['n_opaque'] = rec.get('n_opaque', 0) + 1
    return Ang({'o:' + sympy.srepr(e): Fraction(1)})
