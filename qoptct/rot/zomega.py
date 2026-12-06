# SPDX-License-Identifier: Apache-2.0
"""Exact 2x2 matrices of one-qubit Clifford+T words over Z[1/sqrt2, i] with Python integers (no floating point).

An entry is (a0, a1, a2, a3) meaning (a0 + a1 w + a2 w^2 + a3 w^3) / sqrt2^k, w = exp(i pi/4) = (1+i)/sqrt2,
w^4 = -1; the exponent k is shared by the whole matrix.  Gate matrices (Qiskit conventions, exact):
    h = [[1,1],[1,-1]]/sqrt2   x = [[0,1],[1,0]]   y = [[0,-i],[i,0]]   z = diag(1,-1)
    s = diag(1, w^2)  sdg = diag(1, -w^2)  t = diag(1, w)  tdg = diag(1, -w^3)
    sx = [[1+i, 1-i],[1-i, 1+i]]/2      sxdg = its conjugate
A word is applied in time order (first gate first): M = G_last ... G_first.
`word_distance_upper(word, A)` -> a rational upper bound of min_phi || M - e^{i phi} P(A) ||_op, P(A) = diag(1, e^{iA}).
"""
from fractions import Fraction

from .rigorous import SQRT2_HI, SQRT2_LO, ang_interval, cos_sin, down, sqrt_hi, sqrt_lo, up

__all__ = ['word_matrix', 'word_distance_upper', 'WORD_GATES', 'BadWord']

ONE, ZERO = (1, 0, 0, 0), (0, 0, 0, 0)
W1, W2 = (0, 1, 0, 0), (0, 0, 1, 0)
NEG = lambda e: tuple(-v for v in e)


class BadWord(ValueError):
    pass


def mul(p, q):
    """product in Z[w], w^4 = -1"""
    r = [0] * 4
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    k = i + j
                    if k >= 4:
                        r[k - 4] -= a * b
                    else:
                        r[k] += a * b
    return tuple(r)


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


# gate -> (matrix entries [[a,b],[c,d]], sqrt2 exponent)
WORD_GATES = {
    'h': (((ONE, ONE), (ONE, NEG(ONE))), 1),
    'x': (((ZERO, ONE), (ONE, ZERO)), 0),
    'y': (((ZERO, NEG(W2)), (W2, ZERO)), 0),
    'z': (((ONE, ZERO), (ZERO, NEG(ONE))), 0),
    's': (((ONE, ZERO), (ZERO, W2)), 0),
    'sdg': (((ONE, ZERO), (ZERO, NEG(W2))), 0),
    't': (((ONE, ZERO), (ZERO, W1)), 0),
    'tdg': (((ONE, ZERO), (ZERO, NEG((0, 0, 0, 1)))), 0),
    'sx': ((((1, 0, 1, 0), (1, 0, -1, 0)), ((1, 0, -1, 0), (1, 0, 1, 0))), 2),
    'sxdg': ((((1, 0, -1, 0), (1, 0, 1, 0)), ((1, 0, 1, 0), (1, 0, -1, 0))), 2),
    'id': (((ONE, ZERO), (ZERO, ONE)), 0),
}


def conj(e):
    """complex conjugate in Z[w]: conj(w) = w^7 = -w^3, conj(w^2) = -w^2, conj(w^3) = -w"""
    return (e[0], -e[3], -e[2], -e[1])


def word_matrix(word):
    """word: gate names in time order -> (M, k) with M[i][j] in Z[w], matrix = M / sqrt2^k.  The result is checked
    to be exactly unitary (M^dagger M = 2^k I in Z[w]); BadWord on an unknown gate."""
    M, k = ((ONE, ZERO), (ZERO, ONE)), 0
    for g in word:
        if g not in WORD_GATES:
            raise BadWord('gate %r is not a one-qubit Clifford+T gate' % (g,))
        G, kg = WORD_GATES[g]
        M = tuple(tuple(add(mul(G[i][0], M[0][j]), mul(G[i][1], M[1][j])) for j in range(2)) for i in range(2))
        k += kg
        # reduce: if every coefficient is divisible by 2 (= sqrt2^2), lower k by 2
        while k >= 2 and all(v % 2 == 0 for row in M for e in row for v in e):
            M = tuple(tuple(tuple(v // 2 for v in e) for e in row) for row in M)
            k -= 2
    for i in range(2):
        for j in range(2):
            s = add(mul(conj(M[0][i]), M[0][j]), mul(conj(M[1][i]), M[1][j]))     # (M^dag M)_ij * sqrt2^(2k)
            want = ((1 << k) if i == j else 0, 0, 0, 0)
            if s != want:
                raise AssertionError('internal error: word matrix is not unitary')
    return M, k


def _re_im(e, k):
    """entry (Z[w] element / sqrt2^k) -> ((p, q, m), (p, q, m)) meaning real, imag = (p + q sqrt2) / 2^m (exact)"""
    a0, a1, a2, a3 = e
    out = []
    for u, v in ((a0, a1 - a3), (a2, a1 + a3)):        # Re = u + v/sqrt2, Im = a2 + (a1+a3)/sqrt2, before / sqrt2^k
        if k % 2 == 0:
            out.append((2 * u, v, k // 2 + 1))          # (2u + v sqrt2) / 2^(k/2+1)
        else:
            out.append((v, u, (k + 1) // 2))            # (v + u sqrt2) / 2^((k+1)/2)
    return out


def _ival(pqm):
    p, q, m = pqm
    a, b = q * SQRT2_LO, q * SQRT2_HI
    lo, hi = (a, b) if a <= b else (b, a)
    d = Fraction(1, 1 << m)
    return (p + lo) * d, (p + hi) * d


def _imul(x, y):
    c = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return down(min(c)), up(max(c))


def _iadd(*xs):
    return down(sum(x[0] for x in xs)), up(sum(x[1] for x in xs))


def _ineg(x):
    return -x[1], -x[0]


def _sq_lo(x):
    if x[0] <= 0 <= x[1]:
        return Fraction(0)
    return min(x[0] * x[0], x[1] * x[1])


def word_distance_upper(word, A):
    """Rigorous rational upper bound of  d = min_phi || M - e^{i phi} P(A) ||_op  (P(A) = diag(1, e^{iA}),
    equivalently Rz(A) up to a global phase), M the exact matrix of the Clifford+T `word`, A an exact angle (atoms pi
    and rad).  Both matrices are unitary, so V = P(A)^dagger M is unitary and with eigenvalues e^{ia}, e^{ib}:
    |tr V| = 2 cos(delta/2), d = 2 sin(delta/4), delta = |a - b| in [0, pi]; hence  d = sqrt(2 - |tr V|)  exactly.
    tr V = M00 + e^{-iA} M11 is enclosed with interval arithmetic (rigorous.py) and the bound is
    sqrt_hi(max(0, 2 - sqrt_lo(lower bound of |tr V|^2)))."""
    M, k = word_matrix(word)
    lo, hi = ang_interval(A)
    (c, s) = cos_sin(lo, hi)
    r00, i00 = (_ival(x) for x in _re_im(M[0][0], k))
    r11, i11 = (_ival(x) for x in _re_im(M[1][1], k))
    # e^{-iA} (r11 + i i11) = (c r11 + s i11) + i (c i11 - s r11)
    re = _iadd(r00, _imul(c, r11), _imul(s, i11))
    im = _iadd(i00, _imul(c, i11), _ineg(_imul(s, r11)))
    t2 = _sq_lo(re) + _sq_lo(im)
    gap = 2 - sqrt_lo(t2)
    if gap < 0:
        gap = Fraction(0)
    return sqrt_hi(gap)
