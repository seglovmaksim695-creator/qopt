# SPDX-License-Identifier: Apache-2.0
"""L8: the block certificate of `blockcert` for blocks on up to THREE wires, plus an exact check for named gates.

`certify3` states the same thing as `blockcert.certify` (FINAL equals MID up to a global phase within `total` in the
operator norm; all gates outside the blocks identical and in the same order; every block can be gathered at its last
member), with two differences:
  * a block may act on at most three wires.  The 8x8 matrices are enclosed by the same integer ball arithmetic
    (`blockcert.gates_matrix`, `blockcert.distance_bound`); its radius rule for an embedded 1-qubit gate,
    ||dG (x) I||_F = sqrt(2^(n-1)) ||dG||_F <= 2 ||dG||_F, holds for n <= 3 wires and is refused beyond that here;
  * when the old and the new gates of a block are all NAMED gates without parameters (id h x y z s sdg t tdg sx sxdg cx
    cz swap), their matrices are multiplied EXACTLY in the field Q(i, sqrt 2) and compared entry by entry up to one
    common scalar.  If they agree the block costs exactly 0 (both sides are unitary, so the scalar is a phase).
    Otherwise (or with parameters) the ball bound is used.
Nothing here trusts a synthesiser, a collector or a writer.
"""
from fractions import Fraction

from .blockcert import CertError, GATES_1Q, GATES_2Q, distance_bound, gates_matrix

__all__ = ['certify3', 'block_bound3', 'exact_equal', 'MAX_WIRES']

MAX_WIRES = 3

# ---- exact numbers a + b i + c sqrt2 + d i sqrt2 (a, b, c, d Fractions) -------------------------------------------
_Z = (Fraction(0),) * 4
_O = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))


def _mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    # (a + bi + (c + di) s)(e + fi + (g + hi) s),  s^2 = 2
    p_re, p_im = a * e - b * f, a * f + b * e                    # (a+bi)(e+fi)
    q_re, q_im = c * g - d * h, c * h + d * g                    # (c+di)(g+hi)
    r_re, r_im = a * g - b * h + c * e - d * f, a * h + b * g + c * f + d * e
    return (p_re + 2 * q_re, p_im + 2 * q_im, r_re, r_im)


def _add(x, y):
    return tuple(p + q for p, q in zip(x, y))


def _neg(x):
    return tuple(-p for p in x)


def _num(a=0, b=0, c=0, d=0):
    return (Fraction(a), Fraction(b), Fraction(c), Fraction(d))


_H2 = Fraction(1, 2)
_EXACT_1Q = {
    'id': [[_O, _Z], [_Z, _O]],
    'x': [[_Z, _O], [_O, _Z]],
    'y': [[_Z, _num(0, -1)], [_num(0, 1), _Z]],
    'z': [[_O, _Z], [_Z, _num(-1)]],
    'h': [[_num(0, 0, _H2), _num(0, 0, _H2)], [_num(0, 0, _H2), _num(0, 0, -_H2)]],          # sqrt2 / 2
    's': [[_O, _Z], [_Z, _num(0, 1)]],
    'sdg': [[_O, _Z], [_Z, _num(0, -1)]],
    't': [[_O, _Z], [_Z, _num(0, 0, _H2, _H2)]],                                              # (1 + i) sqrt2 / 2
    'tdg': [[_O, _Z], [_Z, _num(0, 0, _H2, -_H2)]],
    'sx': [[_num(_H2, _H2), _num(_H2, -_H2)], [_num(_H2, -_H2), _num(_H2, _H2)]],
    'sxdg': [[_num(_H2, -_H2), _num(_H2, _H2)], [_num(_H2, _H2), _num(_H2, -_H2)]],
}


def _exact_matrix(gates, qubits):
    """Exact matrix (rows of 4-tuples) of named gates on the wires `qubits`, or None when a gate has parameters / is not
    in the exact table.  Wire qubits[0] is the most significant bit (the convention only has to be the same for both
    sides)."""
    nq = len(qubits)
    dim = 1 << nq
    M = [[_O if i == j else _Z for j in range(dim)] for i in range(dim)]
    bit = lambda k: nq - 1 - k
    for name, ws, prm in gates:
        if prm:
            return None
        try:
            loc = tuple(qubits.index(w) for w in ws)
        except ValueError:
            raise CertError('gate %s on wires %s outside the block %s' % (name, ws, qubits))
        if len(loc) == 1 and name in _EXACT_1Q:
            g = _EXACT_1Q[name]
            m = 1 << bit(loc[0])
            for rr in range(dim):
                if rr & m:
                    continue
                r2 = rr | m
                ra, rb = M[rr], M[r2]
                M[rr] = [_add(_mul(g[0][0], a), _mul(g[0][1], b)) for a, b in zip(ra, rb)]
                M[r2] = [_add(_mul(g[1][0], a), _mul(g[1][1], b)) for a, b in zip(ra, rb)]
        elif len(loc) == 2 and loc[0] != loc[1] and name == 'cx':
            mc, mt = 1 << bit(loc[0]), 1 << bit(loc[1])
            for rr in range(dim):
                if (rr & mc) and not (rr & mt):
                    M[rr], M[rr | mt] = M[rr | mt], M[rr]
        elif len(loc) == 2 and loc[0] != loc[1] and name == 'cz':
            m = (1 << bit(loc[0])) | (1 << bit(loc[1]))
            for rr in range(dim):
                if rr & m == m:
                    M[rr] = [_neg(x) for x in M[rr]]
        elif len(loc) == 2 and loc[0] != loc[1] and name == 'swap':
            ma, mb = 1 << bit(loc[0]), 1 << bit(loc[1])
            for rr in range(dim):
                if (rr & ma) and not (rr & mb):
                    r2 = (rr ^ ma) | mb
                    M[rr], M[r2] = M[r2], M[rr]
        else:
            return None
    return M


def exact_equal(old, new, qubits):
    """True only when both gate lists consist of named parameter-free gates and their exact matrices are equal up to one
    common scalar (cross-multiplication with a non-zero pivot; exact rational arithmetic)."""
    A = _exact_matrix(old, qubits)
    if A is None:
        return False
    B = _exact_matrix(new, qubits)
    if B is None:
        return False
    dim = len(A)
    piv = None
    for i in range(dim):
        for j in range(dim):
            if B[i][j] != _Z:
                piv = (i, j)
                break
        if piv:
            break
    if piv is None or A[piv[0]][piv[1]] == _Z:
        return False
    pa, pb = A[piv[0]][piv[1]], B[piv[0]][piv[1]]
    for i in range(dim):
        for j in range(dim):
            if _mul(A[i][j], pb) != _mul(pa, B[i][j]):
                return False
    return True


def block_bound3(old, new, qubits):
    """old/new: gate lists [(name, wires, params)], qubits: sorted tuple of 1..3 block wires -> Fraction bound of
    min_phase ||U_old - e^{i phi} U_new||_op  (0 exactly when the exact check succeeds)."""
    qubits = tuple(qubits)
    if not 1 <= len(qubits) <= MAX_WIRES or len(set(qubits)) != len(qubits):
        raise CertError('block on %d wires: only 1..%d are supported' % (len(qubits), MAX_WIRES))
    if exact_equal(old, new, qubits):
        return Fraction(0)
    return distance_bound(gates_matrix(old, qubits), gates_matrix(new, qubits))


def certify3(mid, final, plan, nqubits_mid=None, nqubits_final=None):
    """Same contract as blockcert.certify, blocks on at most MAX_WIRES wires.  -> dict(total, blocks=[(qubits, bound)],
    exact=<number of blocks proved exactly>)."""
    if nqubits_mid != nqubits_final:
        raise CertError('different number of qubits')
    is_mem = {}
    for k, (mem, nl) in enumerate(plan):
        if not mem or list(mem) != sorted(set(mem)):
            raise CertError('bad member list')
        if not isinstance(nl, int) or nl < 0:
            raise CertError('bad new length')
        for i in mem:
            if i in is_mem or not 0 <= i < len(mid):
                raise CertError('member index twice or out of range')
            is_mem[i] = k
    info = []
    for k, (mem, nl) in enumerate(plan):
        qs = set()
        for i in mem:
            name, w, cl, prm, cond = mid[i]
            if cl or cond or not ((name in GATES_1Q and len(w) == 1) or (name in GATES_2Q and len(w) == 2 and w[0] != w[1])):
                raise CertError('member %d (%s) is not a plain unitary gate of the supported set' % (i, name))
            qs |= set(w)
        if len(qs) > MAX_WIRES:
            raise CertError('block on more than %d wires' % MAX_WIRES)
        # gathering the members at the last one moves every earlier member to the right across the non-members in
        # between: those must not share a wire with any earlier member (running union W of member wires)
        W = set()
        for i in range(mem[0], mem[-1] + 1):
            if is_mem.get(i) == k:
                W |= set(mid[i][1])
            elif set(mid[i][1]) & W:
                raise CertError('gate %d between the members shares a wire with an earlier member' % i)
        info.append(tuple(sorted(qs)))
    j = 0
    pieces = {}
    for i, g in enumerate(mid):
        k = is_mem.get(i)
        if k is None:
            if j >= len(final) or final[j] != g:
                raise CertError('final gate %d differs from the unchanged mid gate %d' % (j, i))
            j += 1
        elif i == plan[k][0][-1]:
            nl = plan[k][1]
            pieces[k] = final[j:j + nl]
            if len(pieces[k]) != nl:
                raise CertError('final is too short')
            j += nl
    if j != len(final):
        raise CertError('final has extra gates')
    total = Fraction(0)
    blocks = []
    exact = 0
    for k, (mem, nl) in enumerate(plan):
        qs = info[k]
        old = [(mid[i][0], mid[i][1], mid[i][3]) for i in mem]
        new = []
        for g in pieces[k]:
            if g[2] or g[4]:
                raise CertError('classical bits in a new block gate')
            if not set(g[1]) <= set(qs):
                raise CertError('new block gate outside the block wires')
            new.append((g[0], g[1], g[3]))
        b = block_bound3(old, new, qs)
        exact += b == 0
        blocks.append((qs, b))
        total += b
    return dict(total=total, blocks=blocks, exact=exact)
