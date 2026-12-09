# SPDX-License-Identifier: Apache-2.0
"""Skeleton walk (V21): a rigorous upper bound of  min_phi || U_IN - e^{i phi} U_OUT ||  (operator norm) for two circuits
that share their 2-qubit skeleton up to re-synthesis of 2-qubit blocks and of 1-qubit chains (Qiskit O2/O3
ConsolidateBlocks + UnitarySynthesis, Optimize1qGatesDecomposition, ...), on any number of qubits.

Reading.  Both circuits are the gate lists of the STANDARD reader (Qiskit), names by EXACT library class only
(blockcert.gate_list; anything else is refused).  Angles are the doubles Qiskit holds, taken as exact binary fractions.
The caller adds the discrepancy between our exact reading and Qiskit's reading of both files (FIX5).

Normalisation (exact).  Library swaps are removed by relabelling the later gates (g . SWAP = SWAP . g'); the two
circuits must end with the same wire permutation.  Barrier / id / global_phase are dropped (identity up to a phase).
Controlled / 3-qubit library gates are expanded by fixed exact identities into 1-qubit gates, cx and cz (_expand; each
identity is tested against Qiskit Operator in tests/test_v21_skelwalk.py).

Walk.  Invariant after every step k:   min_phi || IN_k - e^{i phi} L_k . OUT_k ||  <=  err_k,
where IN_k, OUT_k are DAG prefixes of the two circuits and L_k = (x)_q R_q is a tensor product of EXACT 1-qubit
unitaries (true values; we hold rigorous balls around them).
  * a 1-qubit gate g of IN on q:   R_q <- g R_q        (exact, the invariant is unchanged)
  * a 1-qubit gate h of OUT on q:  R_q <- R_q h^dag    (exact)
  * a block step on wires (a, b): B_in = the maximal run of IN gates on {a, b} at the front, B_out the same for OUT (either
    may be empty = identity).  X = B_in (R_a (x) R_b) B_out^dag.  A float fit X ~ A (x) B is turned into EXACTLY unitary
    A', B' with rational entries (stereographic parametrisation of SU(2)); then
        err_{k+1} = err_k + d,   d >= min_psi || X - e^{i psi} A' (x) B' ||   (blockcert.distance_bound: integer balls)
    and R_a, R_b <- A', B'.  Proof of the step: IN_{k+1} - e^{i(phi+psi)} L' OUT_{k+1}
        = B_in (IN_k - e^{i phi} L OUT_k) + e^{i phi} (B_in L - e^{i psi} L' B_out) OUT_k,
    and || B_in L - e^{i psi} L' B_out || = || X - e^{i psi} A' (x) B' ||  (unitary invariance; the other factors of L
    are unchanged and cancel).
  * end: err += sum_q min_phi || R_q - e^{i phi} I ||  (telescoping over the tensor factors).
Every number in err is a rigorous upper bound (integers with outward rounding); floats only CHOOSE A', B' and the order
of the steps (a bad choice gives a larger bound, never a wrong one).

Lower bound (for refutations).  product_lower_bound: for a basis input |x>, a circuit made of gates that keep a product
state (1-qubit gates, diagonal 2-qubit gates and cx with a control in a basis state, ...) is tracked qubit by qubit with
rigorous balls; a qubit that must be a basis state but is only close to one is replaced by it and the exact cost is
added (delta).  Then  min_phi ||(U - e^{i phi} V)|x>|| >= sqrt(2 - 2 (|<u~|v~>| + delta_U + delta_V))  is a rigorous lower
bound of the distance of U and V.
"""
import math
import time
from fractions import Fraction

from . import blockcert as bc
from .blockcert import ONE, P, CertError
from .rigorous import sqrt_hi, sqrt_lo

__all__ = ['WalkFail', 'read_gates', 'prepare', 'walk', 'walk_texts', 'product_lower_bound', 'refute_lower']


class WalkFail(ValueError):
    """The walk cannot be done (unsupported gate, different final permutation, ...): no bound, the answer stays UNKNOWN."""


_SKIP = {'barrier', 'id', 'global_phase'}
_DIAG1 = {'z', 's', 'sdg', 't', 'tdg', 'p', 'u1', 'rz'}


# ------------------------------------------------------------------------------------------------------ reading
def read_gates(text):
    """OpenQASM text -> (n, gate list of the standard reader); WalkFail if Qiskit cannot read it or an angle is not numeric."""
    from ..stdgate import qiskit_read
    try:
        from .qasm import expand_custom
        qc, _ = qiskit_read(text)
        gl = bc.gate_list(expand_custom(qc))
    except CertError as e:
        raise WalkFail(str(e)) from None
    except Exception as e:  # noqa: BLE001 -- any failure of the standard reader means "no walk"
        raise WalkFail('the standard reader cannot read it: %s: %s' % (type(e).__name__, str(e)[:200])) from None
    return qc.num_qubits, gl


def _ccx(a, b, c):
    return [('h', (c,), ()), ('cx', (b, c), ()), ('tdg', (c,), ()), ('cx', (a, c), ()), ('t', (c,), ()),
            ('cx', (b, c), ()), ('tdg', (c,), ()), ('cx', (a, c), ()), ('t', (b,), ()), ('t', (c,), ()),
            ('h', (c,), ()), ('cx', (a, b), ()), ('t', (a,), ()), ('tdg', (b,), ()), ('cx', (a, b), ())]


def _expand(name, w, prm):
    """One library gate -> exact equivalent list of gates of blockcert (1-qubit set, cx, cz).  Exact identities
    (including the global phase); parameters are exact Fractions."""
    F = [Fraction(x) for x in prm]
    if name in bc.GATES_1Q:
        if len(w) != 1 or len(F) != bc.NPARAM.get(name, 0):
            raise WalkFail('bad gate %s on %s' % (name, w))
        return [(name, w, tuple(F))]
    if name in ('cx', 'cz'):
        return [(name, w, ())]
    if len(w) == 2:
        a, b = w
        cx = ('cx', (a, b), ())
        if name in ('cp', 'cu1'):
            h = F[0] / 2
            return [('p', (a,), (h,)), cx, ('p', (b,), (-h,)), cx, ('p', (b,), (h,))]
        if name == 'crz':
            h = F[0] / 2
            return [('rz', (b,), (h,)), cx, ('rz', (b,), (-h,)), cx]
        if name == 'cry':
            h = F[0] / 2
            return [('ry', (b,), (h,)), cx, ('ry', (b,), (-h,)), cx]
        if name == 'crx':
            h = F[0] / 2
            return [('h', (b,), ()), ('rz', (b,), (h,)), cx, ('rz', (b,), (-h,)), cx, ('h', (b,), ())]
        if name == 'cy':
            return [('sdg', (b,), ()), cx, ('s', (b,), ())]
        if name == 'ch':
            return [('s', (b,), ()), ('h', (b,), ()), ('t', (b,), ()), cx, ('tdg', (b,), ()), ('h', (b,), ()),
                    ('sdg', (b,), ())]
        if name == 'rzz':
            return [cx, ('rz', (b,), (F[0],)), cx]
        if name == 'rxx':
            return [('h', (a,), ()), ('h', (b,), ()), cx, ('rz', (b,), (F[0],)), cx, ('h', (a,), ()), ('h', (b,), ())]
    if len(w) == 3:
        a, b, c = w
        if name == 'ccx':
            return _ccx(a, b, c)
        if name == 'ccz':
            return [('h', (c,), ())] + _ccx(a, b, c) + [('h', (c,), ())]
        if name == 'cswap':
            return [('cx', (c, b), ())] + _ccx(a, b, c) + [('cx', (c, b), ())]
    raise WalkFail('gate not supported by the skeleton walk: %s on %d qubits' % (name, len(w)))


def prepare(gl, n):
    """Standard-reader gate list -> (gates, origin, perm): gates [(name, wires, params)] of the blockcert set with the
    library swaps removed by relabelling; origin[i] = index of the gl entry gate i comes from; perm = final relabelling."""
    m = list(range(n))
    out, origin = [], []
    for idx, (name, ws, cl, prm, cond) in enumerate(gl):
        if cl or cond:
            raise WalkFail('classical bits or a condition on %s' % name)
        if name in _SKIP:
            continue
        if name == 'swap':
            if len(ws) != 2 or ws[0] == ws[1]:
                raise WalkFail('bad swap')
            a, b = ws
            m[a], m[b] = m[b], m[a]
            continue
        if name.startswith('?') or name in ('measure', 'reset', 'delay'):
            raise WalkFail('instruction not supported by the skeleton walk: %s' % name[:60])
        for g in _expand(name, tuple(m[w] for w in ws), prm):
            out.append(g)
            origin.append(idx)
    return out, origin, tuple(m)


# ------------------------------------------------------------------------------------------- balls (fixed point)
# ball = [M, r]: M a d x d matrix of (re, im) integers (unit 2^-P), r an integer with ||M_true - M||_F <= r * 2^-P,
# M_true UNITARY.
def _ident(d):
    return [bc._identity(d), 0]


def _dag(A):
    M, r = A
    d = len(M)
    return [[(M[j][i][0], -M[j][i][1]) for j in range(d)] for i in range(d)], r


def _mm(A, B):
    """ball of A_true B_true (both unitary): ||AB - A0B0||_F <= rA + (1 + rA) rB, plus rounding of A0B0
    (each real product pair is floored once: < d ulp per component per entry -> Frobenius < 2 d^2 ulp)."""
    (X, ra), (Y, rb) = A, B
    d = len(X)
    out = []
    for i in range(d):
        row = []
        Xi = X[i]
        for j in range(d):
            re = im = 0
            for k in range(d):
                a, b = Xi[k], Y[k][j]
                re += (a[0] * b[0] - a[1] * b[1]) >> P
                im += (a[0] * b[1] + a[1] * b[0]) >> P
            row.append((re, im))
        out.append(row)
    r = ra + rb + (-((-ra * rb) >> P)) + 2 * d * d + 2
    return [out, r]


def _kron(A, B):
    """ball of A_true (x) B_true (2x2 unitaries): ||(x)||_F <= rA ||B||_F + ||A0||_F rB <= 2 rA + (2 + rA) rB,
    plus rounding (< 2 ulp per entry, 16 entries)."""
    (X, ra), (Y, rb) = A, B
    out = [[None] * 4 for _ in range(4)]
    for i1 in range(2):
        for i2 in range(2):
            for j1 in range(2):
                for j2 in range(2):
                    a, b = X[i1][j1], Y[i2][j2]
                    out[2 * i1 + i2][2 * j1 + j2] = ((a[0] * b[0] - a[1] * b[1]) >> P, (a[0] * b[1] + a[1] * b[0]) >> P)
    r = 2 * ra + 2 * rb + (-((-ra * rb) >> P)) + 64
    return [out, r]


def _to_complex(A):
    import numpy as np
    M = A[0]
    return np.array([[complex(e[0] / ONE, e[1] / ONE) for e in row] for row in M])


def _fx(x):                       # exact Fraction -> nearest-below integer in units 2^-P
    return (x.numerator << P) // x.denominator


def _su2_exact(U):
    """float 2x2 (close to unitary) -> ball of an EXACTLY unitary matrix with rational entries close to U up to a
    phase: [[x0 + i x1, -(x2 - i x3)], [x2 + i x3, x0 - i x1]], x0^2 + x1^2 + x2^2 + x3^2 = 1 exactly
    (stereographic parametrisation with rational v; x0 >= 0 after an overall sign)."""
    import numpy as np
    W, _, Zh = np.linalg.svd(U)
    V = W @ Zh
    det = np.linalg.det(V)
    V = V / np.sqrt(det)
    a, b = V[0, 0], V[1, 0]
    x = np.array([a.real, a.imag, b.real, b.imag])
    nx = np.linalg.norm(x)
    x = x / nx if nx > 0 else np.array([1.0, 0, 0, 0])
    if x[0] < 0:
        x = -x
    S = 1 << 64
    v = [Fraction(int(round(float(t) / (1.0 + x[0]) * S)), S) for t in x[1:]]
    s = sum(t * t for t in v)
    den = 1 + s
    x0 = (1 - s) / den
    x1, x2, x3 = (2 * t / den for t in v)
    ent = [[(x0, x1), (-x2, x3)], [(x2, x3), (x0, -x1)]]
    M = [[(_fx(re), _fx(im)) for re, im in row] for row in ent]
    return [M, 8]                  # flooring: < 1 ulp per component, 8 components -> Frobenius < 4 ulp; 8 is safe


_IDB = None


def _id2():
    global _IDB
    if _IDB is None:
        _IDB = _ident(2)
    return _IDB


def _gate1(name, prm):
    g, rho = bc._gate_ball(name, list(prm))
    return [g, rho]


# --------------------------------------------------------------------------------------------------------- walk
_XDIAG1 = {'x', 'sx', 'sxdg', 'rx'}


def _basis(g, w):
    """'Z' / 'X' if the gate g = (name, wires, params) of the walk set is diagonal in that basis on wire w, else None"""
    name, ws, _ = g
    if len(ws) == 1:
        return 'Z' if name in _DIAG1 else ('X' if name in _XDIAG1 else None)
    if name == 'cz':
        return 'Z'
    if name == 'cx':
        return 'Z' if w == ws[0] else 'X'
    return None


def _commute(g, h):
    """sufficient condition for g h = h g: on every shared wire both are diagonal in the same basis"""
    sh = set(g[1]) & set(h[1])
    for w in sh:
        bg = _basis(g, w)
        if bg is None or bg != _basis(h, w):
            return False
    return True


class _Side:
    """Gates of one circuit with per-wire queues.  ph[logical] = physical wire, lg[physical] = logical wire: the OUT side
    may be relabelled during the walk (a block that is a SWAP up to local gates, see Walk); the IN side never is."""

    def __init__(self, gates, n):
        self.g = gates
        self.wl = [[] for _ in range(n)]
        for i, (_, ws, _) in enumerate(gates):
            for w in ws:
                self.wl[w].append(i)
        self.pos = [0] * n
        self.ph = list(range(n))
        self.lg = list(range(n))

    def front(self, w, pos=None):
        """first gate index not yet consumed on LOGICAL wire w"""
        p = self.ph[w]
        k = self.pos[p] if pos is None else pos[p]
        lst = self.wl[p]
        return lst[k] if k < len(lst) else None

    def wires(self, i):
        """logical wires of gate i"""
        return tuple(self.lg[w] for w in self.g[i][1])

    def done(self):
        return all(p == len(l) for p, l in zip(self.pos, self.wl))

    def run(self, a, b):
        """indices of the maximal run on logical {a, b} at the front (dry) -> (list, {physical: new position})"""
        pos = {self.ph[a]: self.pos[self.ph[a]], self.ph[b]: self.pos[self.ph[b]]}
        out = []
        while True:
            moved = False
            for w in (a, b):
                i = self.front(w, pos)
                if i is None:
                    continue
                ws = self.wires(i)
                if len(ws) == 1:
                    pos[self.ph[w]] += 1
                    out.append(i)
                    moved = True
                elif set(ws) == {a, b} and self.front(a, pos) == i and self.front(b, pos) == i:
                    pos[self.ph[a]] += 1
                    pos[self.ph[b]] += 1
                    out.append(i)
                    moved = True
            if not moved:
                return out, pos

    def ready(self):
        """{(a, b) logical, sorted: gate index} of the 2-qubit gates at the front of both their wires"""
        out = {}
        for w in range(len(self.wl)):
            i = self.front(w)
            if i is None:
                continue
            ws = self.wires(i)
            if len(ws) == 2 and w == min(ws) and self.front(max(ws)) == i:
                out[(min(ws), max(ws))] = i
        return out

    def bring(self, a, b, look=64):
        """V22: exact rewrite of the NOT yet consumed gates.  The first 2-qubit gate i on logical {a, b} is moved to the
        front of both its wires when it commutes with every gate before it on those wires (on each shared wire both
        gates are diagonal in the same basis, Z or X: then they commute).  i is then at the front of all its wires, so
        the new per-wire orders are acyclic and the unitary of the rest is unchanged.  -> undo token or None."""
        pa, pb = self.ph[a], self.ph[b]
        la, lb = self.wl[pa], self.wl[pb]
        ka, kb = self.pos[pa], self.pos[pb]
        ia = None
        for t in range(ka, min(len(la), ka + look)):
            ws = self.g[la[t]][1]
            if len(ws) == 2 and {self.lg[x] for x in ws} == {a, b}:
                ia = t
                break
        if ia is None or ia == ka and lb[kb:kb + 1] == [la[ia]]:
            return None
        i = la[ia]
        try:
            ib = lb.index(i, kb, min(len(lb), kb + look))
        except ValueError:
            return None
        for lst, k0, k1 in ((la, ka, ia), (lb, kb, ib)):
            for t in range(k0, k1):
                if not _commute(self.g[lst[t]], self.g[i]):
                    return None
        tok = (pa, list(la), pb, list(lb))
        la.insert(ka, la.pop(ia))
        lb.insert(kb, lb.pop(ib))
        return tok

    def undo(self, tok):
        pa, la, pb, lb = tok
        self.wl[pa] = la
        self.wl[pb] = lb

    def swap_logical(self, a, b):
        """D' = S_ab D: the OUT gates that acted on logical a now act on logical b and vice versa"""
        pa, pb = self.ph[a], self.ph[b]
        self.ph[a], self.ph[b] = pb, pa
        self.lg[pa], self.lg[pb] = b, a


def _swap_cols(X):
    """ball of X . SWAP (exact column permutation; wire order (a, b) with a = MSB: basis 01 <-> 10)"""
    M, r = X
    return [[[row[0], row[2], row[1], row[3]] for row in M], r]


def _fit(Xf):
    """float 4x4 -> (exact ball A, exact ball B, float error of the best phase)"""
    import numpy as np
    M = Xf.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
    U, S, Vh = np.linalg.svd(M)
    s = math.sqrt(max(S[0], 0.0))
    Ae = _su2_exact((U[:, 0] * s).reshape(2, 2))
    Be = _su2_exact((Vh[0, :] * s).reshape(2, 2))
    Y = np.kron(_to_complex(Ae), _to_complex(Be))
    tr = np.vdot(Y, Xf)
    c = tr / abs(tr) if abs(tr) > 1e-12 else 1.0
    return Ae, Be, float(np.linalg.norm(Xf - c * Y))


def _su2_near_id(x1, x2, x3, S=1 << 120):
    """exact rational SU(2) [[x0 + i x1, -(x2 - i x3)], [x2 + i x3, x0 - i x1]] with (x1, x2, x3) ~ the given small floats
    (stereographic parametrisation, resolution 2^-120) -> ball"""
    v = [Fraction(int(round(t / 2 * S)), S) for t in (x1, x2, x3)]
    s = sum(t * t for t in v)
    den = 1 + s
    x0 = (1 - s) / den
    y1, y2, y3 = (2 * t / den for t in v)
    ent = [[(x0, y1), (-y2, y3)], [(y2, y3), (x0, -y1)]]
    return [[[(_fx(re), _fx(im)) for re, im in row] for row in ent], 8]


def _refine(X, Ae, Be):
    """X ~ c (A (x) B) to float precision -> A'', B'' (exact unitary balls) with X ~ c' (A'' (x) B'') to ~1e-30 when
    X really is a tensor product: Y = X (A (x) B)^dagger = c (I + Z), Z small, is computed in integers; the linear part
    of Z gives the corrections a = I + e_a, b = I + e_b (partial traces).  Only a choice: the caller bounds the result."""
    import numpy as np
    Y = _mm(X, _dag(_kron(Ae, Be)))[0]
    tr = sum(complex(Y[i][i][0], Y[i][i][1]) for i in range(4))
    if abs(tr) == 0:
        return Ae, Be
    Q = 1 << 110
    cr, ci = int(round(tr.real / abs(tr) * Q)), int(round(tr.imag / abs(tr) * Q))
    sc = float(1 << (P + 110))
    Z = np.zeros((4, 4), dtype=complex)
    for i in range(4):
        for j in range(4):
            yr, yi = Y[i][j]
            zr = cr * yr + ci * yi - ((1 << (P + 110)) * (cr * cr + ci * ci) // (Q * Q) if i == j else 0)
            zi = cr * yi - ci * yr
            Z[i, j] = complex(zr / sc, zi / sc)
    if not np.all(np.isfinite(Z)) or np.abs(Z).max() > 1e-6:
        return Ae, Be
    Zt = Z.reshape(2, 2, 2, 2)
    ma = np.einsum('ikjk->ij', Zt) / 2                     # Tr_2 / 2
    mb = np.einsum('kikj->ij', Zt) / 2                     # Tr_1 / 2
    out = []
    for m in (ma, mb):
        e = (m - m.conj().T) / 2                           # anti-Hermitian part
        e = e - np.trace(e) / 2 * np.eye(2)                # traceless: su(2)
        out.append(_su2_near_id(e[0, 0].imag, e[1, 0].real, e[1, 0].imag))
    return _mm(out[0], Ae), _mm(out[1], Be)


class Walk:
    """Invariant: IN'_k ~ (x)_q R_q . D . OUT'_k (IN', OUT' = the swap-relabelled gate lists of prepare, D a wire
    permutation operator held as the logical<->physical maps of the OUT side)."""

    def __init__(self, n, gin, gout):
        self.n = n
        self.A = _Side(gin, n)
        self.B = _Side(gout, n)
        self.R = [_id2() for _ in range(n)]
        self.err = Fraction(0)
        self.steps = dict(matched=0, local_in=0, local_out=0, swap_fits=0)
        self.lossy = []            # [(kind, pair, float error, IN gate indices, OUT gate indices)]

    def _flush(self, w):
        for side, left in ((self.A, True), (self.B, False)):
            while True:
                i = side.front(w)
                if i is None:
                    break
                name, ws, prm = side.g[i]
                if len(ws) != 1:
                    break
                G = _gate1(name, prm)
                self.R[w] = _mm(G, self.R[w]) if left else _mm(self.R[w], _dag(G))
                side.pos[side.ph[w]] += 1

    @staticmethod
    def _block(side, idx, qs):
        if not idx:
            return _ident(4)
        M, r = bc.gates_matrix([(side.g[i][0], side.wires(i), side.g[i][2]) for i in idx], qs)
        return [M, r]

    def _candidate(self, a, b, use_in, use_out):
        ia, pa = self.A.run(a, b) if use_in else ([], None)
        ib, pb = self.B.run(a, b) if use_out else ([], None)
        qs = (a, b)
        K = _kron(self.R[a], self.R[b])
        X = _mm(_mm(self._block(self.A, ia, qs), K), _dag(self._block(self.B, ib, qs)))
        Xf = _to_complex(X)
        Ae, Be, ef = _fit(Xf)
        sw = False
        if ef > 1e-6:
            XS = _swap_cols(X)
            Ae2, Be2, ef2 = _fit(_to_complex(XS))
            if ef2 < ef:
                X, Ae, Be, ef, sw = XS, Ae2, Be2, ef2, True
        return dict(a=a, b=b, ia=ia, ib=ib, pa=pa, pb=pb, X=X, Ae=Ae, Be=Be, ef=ef, swap=sw)

    def _commit(self, c):
        a, b = c['a'], c['b']
        # V22: a second, high-precision correction of the float fit (only a better CHOICE of A', B')
        try:
            c['Ae'], c['Be'] = _refine(c['X'], c['Ae'], c['Be'])
        except Exception:  # noqa: BLE001 -- keep the float fit
            pass
        # X (or X.SWAP) ~ A (x) B: the rigorous cost of the step
        d = bc.distance_bound(c['X'], _kron(c['Ae'], c['Be']))
        self.err += d
        self.R[a], self.R[b] = c['Ae'], c['Be']
        for side, p in ((self.A, c['pa']), (self.B, c['pb'])):
            if p is not None:
                for w, k in p.items():
                    side.pos[w] = k
        if c['swap']:
            # B_in K B_out^dag ~ (A (x) B) S  =>  IN_{k+1} ~ (..A (x) B..) S D OUT_{k+1}
            self.B.swap_logical(a, b)
            self.steps['swap_fits'] += 1
        kind = 'matched' if c['ia'] and c['ib'] else ('local_in' if c['ia'] else 'local_out')
        self.steps[kind] += 1
        if kind != 'matched' or c['ef'] > 1e-13:
            self.lossy.append((kind, (a, b), c['ef'], list(c['ia']), list(c['ib'])))
        self._flush(a)
        self._flush(b)
        return d

    def _enables(self, c, ra, rb):
        """after the local step c, is a pair (other than c's) at the front of both its wires on that side and ready on
        the other side?"""
        side, other_ready, pmap = (self.A, rb, c['pa']) if c['ia'] else (self.B, ra, c['pb'])
        pos = list(side.pos)
        for w, k in (pmap or {}).items():
            pos[w] = k
        for w in (c['a'], c['b']):
            i = side.front(w, pos)
            if i is None:
                continue
            ws = side.wires(i)
            if len(ws) != 2:
                continue
            x = ws[0] if ws[1] == w else ws[1]
            if side.front(x, pos) == i and (min(ws), max(ws)) in other_ready:
                return True
        return False

    def run(self, limit, deadline):
        """-> err (Fraction).  WalkFail when the bound exceeds `limit` (Fraction or None) or time is out."""
        for w in range(self.n):
            self._flush(w)
        tight = 1e-11
        brings, max_brings = 0, 4 * (len(self.A.g) + len(self.B.g)) + 16
        while True:
            if time.time() > deadline:
                raise WalkFail('time budget exhausted (bound so far %.3g)' % float(self.err))
            ra, rb = self.A.ready(), self.B.ready()
            if not ra and not rb:
                break
            chosen = None
            cands = []
            for p in ra:
                if p in rb:
                    c = self._candidate(p[0], p[1], True, True)
                    if c['ef'] < tight:
                        chosen = c
                        break
                    cands.append(c)
            if chosen is None:
                for p in ra:
                    cands.append(self._candidate(p[0], p[1], True, False))
                for p in rb:
                    cands.append(self._candidate(p[0], p[1], False, True))
                chosen = min(cands, key=lambda c: c['ef'])
                if chosen['ef'] > 1e-12 and not (chosen['ia'] and chosen['ib']):
                    # V22 (only a choice): prefer a local step after which some pair is ready on BOTH sides, when it
                    # costs at most 4x the cheapest one.  Without it a phase missing in OUT made the walk consume the
                    # smaller OUT phases one by one as local steps (canary k106) and lose the lower bound.
                    en = [c for c in cands if not (c['ia'] and c['ib']) and self._enables(c, ra, rb)]
                    if en:
                        e = min(en, key=lambda c: c['ef'])
                        if e['ef'] <= 4 * chosen['ef']:
                            chosen = e
                if chosen['ef'] > 1e-2 and brings < max_brings:
                    # V22: a costly step (a structural mismatch, not a small numeric difference: with 1e-6 a dropped
                    # tiny phase made the walk split later blocks and lose the lower bound -- canary k106).  Try to make
                    # a pair ready on both sides by an exact commutation (bring); keep it only if the new matched step
                    # is cheaper, else undo.  Walks without a step above 1e-2 are unchanged.
                    for side, pairs in ((self.A, [p for p in rb if p not in ra]), (self.B, [p for p in ra if p not in rb])):
                        for p in pairs:
                            tok = side.bring(p[0], p[1])
                            if tok is None:
                                continue
                            brings += 1
                            c2 = self._candidate(p[0], p[1], True, True)
                            if c2['ef'] < chosen['ef']:
                                chosen = c2
                                self.steps['brings'] = self.steps.get('brings', 0) + 1
                                break
                            side.undo(tok)
                        else:
                            continue
                        break
                if limit is not None and chosen['ef'] > 2 * float(limit - self.err) + 1e-300:
                    raise WalkFail('no step fits: the best block step (%s on %s) costs ~%.3g, more than what is left '
                                   'of eps' % ('matched' if chosen['ia'] and chosen['ib'] else 'local',
                                               (chosen['a'], chosen['b']), chosen['ef']))
            self._commit(chosen)
            if limit is not None and self.err > limit:
                raise WalkFail('the bound so far %.3g exceeds eps' % float(self.err))
        if not (self.A.done() and self.B.done()):
            raise WalkFail('the walk stopped before the end of the circuits')
        I2 = _id2()
        for w in range(self.n):
            self.err += bc.distance_bound(self.R[w], I2)
        if limit is not None and self.err > limit:
            raise WalkFail('the bound %.3g exceeds eps (after the final 1-qubit residuals)' % float(self.err))
        return self.err


def walk(n, gl_in, gl_out, limit=None, budget=60.0):
    """Standard-reader gate lists of IN and OUT on n qubits -> dict(bound=Fraction, steps, lossy).  WalkFail if no bound
    <= limit can be given.  bound >= min_phi || U_IN - e^{i phi} U_OUT ||  (Qiskit readings)."""
    gin, oin, pin = prepare(gl_in, n)
    gout, oout, pout = prepare(gl_out, n)
    w = Walk(n, gin, gout)
    err = w.run(limit, time.time() + budget)
    # IN = P_in IN', OUT = P_out OUT', IN' ~ R D OUT'  =>  need D = P_in^dag P_out, i.e. (in maps)
    # lo^{-1}[x] = pout[pin^{-1}[x]] for every wire x, lo = w.B.lg (D g_x D^dag = g_{lo[x]}), lo^{-1} = w.B.ph
    pin_inv = [0] * n
    for x, y in enumerate(pin):
        pin_inv[y] = x
    if any(w.B.ph[x] != pout[pin_inv[x]] for x in range(n)):
        raise WalkFail('the two circuits end with different wire permutations')
    # lossy steps: the ORIGINAL multi-qubit gates whose expansion has a multi-qubit gate in the step (a 1-qubit piece of
    # the expansion of a neighbouring gate may sit in the same run; that neighbour is not part of the step)
    lossy = [(k, p, ef, sorted({oin[i] for i in ia if len(gin[i][1]) >= 2}),
              sorted({oout[i] for i in ib if len(gout[i][1]) >= 2})) for k, p, ef, ia, ib in w.lossy]
    return dict(bound=err, steps=w.steps, lossy=lossy, gates_in=len(gin), gates_out=len(gout))


def walk_texts(ref_text, out_text, limit=None, budget=60.0):
    n1, gl1 = read_gates(ref_text)
    n2, gl2 = read_gates(out_text)
    if n1 != n2:
        raise WalkFail('different number of qubits')
    return walk(n1, gl1, gl2, limit, budget)


# ------------------------------------------------------------------------------------- product-state lower bound
def _diag2(name, prm):
    """2-qubit diagonal library gates -> 4 phases as Fractions-of-pi or radians: list of ('rad', Fraction) / ('pi', Fraction)"""
    F = [Fraction(x) for x in prm]
    z = ('rad', Fraction(0))
    if name in ('cp', 'cu1'):
        return [z, z, z, ('rad', F[0])]
    if name == 'cz':
        return [z, z, z, ('pi', Fraction(1))]
    if name == 'crz':
        return [z, z, ('rad', -F[0] / 2), ('rad', F[0] / 2)]
    if name == 'rzz':
        h = F[0] / 2
        return [('rad', -h), ('rad', h), ('rad', h), ('rad', -h)]
    return None


def _phase_ball(ph):
    kind, v = ph
    if v == 0:
        return (ONE, 0), 0
    c, s = bc._cs_pi(v) if kind == 'pi' else bc._cs(v)
    re, im = ((c[0] + c[1]) >> 1, (s[0] + s[1]) >> 1)
    rad = (c[1] - c[0]) + (s[1] - s[0]) + 2
    return (re, im), rad


class _PS:
    """product state: per qubit ('b', bit) or ('v', [(re, im), (re, im)], r) with ||v_true - v|| <= r (units 2^-P)."""

    def __init__(self, bits):
        """bits: per qubit 0, 1 (Z basis) or '+', '-' (X basis: H applied to |0>, |1>)"""
        self.q = [('b', 1 if b in (1, '1', '-') else 0) for b in bits]
        self.delta = Fraction(0)
        for w, b in enumerate(bits):
            if b in ('+', '-'):
                self.apply1(w, 'h', ())

    def apply1(self, w, name, prm):
        st = self.q[w]
        if st[0] == 'b':
            if name in _DIAG1 or name == 'id':
                return
            if name in ('x', 'y'):
                self.q[w] = ('b', 1 - st[1])
                return
            v, r = [((ONE, 0) if st[1] == 0 else (0, 0)), ((0, 0) if st[1] == 0 else (ONE, 0))], 0
        else:
            v, r = st[1], st[2]
        g, rho = bc._gate_ball(name, list(prm))
        self.q[w] = ('v',) + self._gv(g, rho, v, r)

    @staticmethod
    def _gv(g, rho, v, r):
        out = []
        for i in range(2):
            re = im = 0
            for k in range(2):
                a, b = g[i][k], v[k]
                re += (a[0] * b[0] - a[1] * b[1]) >> P
                im += (a[0] * b[1] + a[1] * b[0]) >> P
            out.append((re, im))
        # ||Gv - G0 v0|| <= r + rho (1 + r) + rounding (< 2 ulp per component, 4 components)
        return out, r + rho + (-((-rho * r) >> P)) + 8

    def phase(self, w, z0, z1):
        """apply diag(z0, z1) (z = ((re, im), rad)) to qubit w"""
        st = self.q[w]
        if st[0] == 'b':
            return
        g = [[z0[0], (0, 0)], [(0, 0), z1[0]]]
        self.q[w] = ('v',) + self._gv(g, z0[1] + z1[1], st[1], st[2])

    def need_basis(self, w):
        """-> bit; snaps a qubit close to a basis state (cost added to delta).  None if it is not close to one."""
        st = self.q[w]
        if st[0] == 'b':
            return st[1]
        v, r = st[1], st[2]
        m2 = [Fraction(e[0] * e[0] + e[1] * e[1], 1 << (2 * P)) for e in v]
        bit = 0 if m2[0] >= m2[1] else 1
        if m2[1 - bit] > Fraction(1, 10 ** 12):
            return None
        # |v_true[bit]| >= |v[bit]| - r ; || v_true - e^{ia}|bit> ||^2 = 2 - 2 |v_true[bit]| (best a)
        lo = sqrt_lo(m2[bit]) - Fraction(r, ONE)
        cost = sqrt_hi(max(Fraction(0), 2 - 2 * lo)) if lo < 1 else Fraction(0)
        self.delta += cost
        self.q[w] = ('b', bit)
        return bit

    def apply2(self, name, ws, prm):
        a, b = ws
        D = _diag2(name, prm)
        if D is not None:
            for w, o in ((a, b), (b, a)):
                bit = self.q[o][1] if self.q[o][0] == 'b' else None
                if bit is not None:
                    # D indexed by (bit_a, bit_b), a = MSB
                    z = [D[2 * x + bit] for x in (0, 1)] if w == a else [D[2 * bit + x] for x in (0, 1)]
                    self.phase(w, _phase_ball(z[0]), _phase_ball(z[1]))
                    return True
            for o in (a, b):
                if self.need_basis(o) is not None:
                    return self.apply2(name, ws, prm)
            return False
        if name == 'cx':
            bit = self.need_basis(a)
            if bit is not None:
                if bit:
                    self.apply1(b, 'x', ())
                return True
            # target in an X eigenstate |+> / |->: CX leaves it and applies Z^s to the control (phase kickback)
            sgn = self.need_xbasis(b)
            if sgn is None:
                return False
            if sgn:
                self.apply1(a, 'z', ())
            return True
        return False

    def need_xbasis(self, w):
        """-> 0 for |+>, 1 for |->; snaps a qubit close to one of them (cost added to delta).  None otherwise."""
        st = self.q[w]
        if st[0] == 'b':
            return None
        v, r = st[1], st[2]
        m2 = []
        for sg in (1, -1):
            re, im = v[0][0] + sg * v[1][0], v[0][1] + sg * v[1][1]
            m2.append(Fraction(re * re + im * im, 2 << (2 * P)))        # |<s|v>|^2 = |v0 +- v1|^2 / 2
        sgn = 0 if m2[0] >= m2[1] else 1
        if m2[1 - sgn] > Fraction(1, 10 ** 12):
            return None
        lo = sqrt_lo(m2[sgn]) - Fraction(r, ONE)                       # |<s|v_true>| >= |<s|v>| - r
        cost = sqrt_hi(max(Fraction(0), 2 - 2 * lo)) if lo < 1 else Fraction(0)
        self.delta += cost
        h = bc._isqrt2()[0]                                            # interval of 1/sqrt2
        mid = (h[0] + h[1]) >> 1
        rad = 2 * (h[1] - h[0]) + 4
        self.q[w] = ('v', [(mid, 0), ((-mid if sgn else mid), 0)], rad)
        return sgn


def product_state(n, gl, bits):
    """track the standard-reader gate list on |bits> -> _PS, or None if some gate would entangle"""
    m = list(range(n))
    ps = _PS(bits)
    for name, ws, cl, prm, cond in gl:
        if cl or cond:
            return None
        if name in _SKIP:
            continue
        if name == 'swap':
            a, b = ws
            m[a], m[b] = m[b], m[a]
            continue
        w = tuple(m[x] for x in ws)
        if len(w) == 1 and name in bc.GATES_1Q:
            ps.apply1(w[0], name, [Fraction(x) for x in prm])
        elif len(w) == 2:
            if not ps.apply2(name, w, prm):
                return None
        else:
            return None
    return ps, tuple(m)


def _overlap_hi(s, t):
    """upper bound of |<s_true|t_true>| for two single-qubit states"""
    if s[0] == 'b' and t[0] == 'b':
        return Fraction(1) if s[1] == t[1] else Fraction(0)
    def vec(st):
        if st[0] == 'b':
            return ([(ONE, 0), (0, 0)] if st[1] == 0 else [(0, 0), (ONE, 0)]), 0
        return st[1], st[2]
    (u, ru), (v, rv) = vec(s), vec(t)
    re = sum(a[0] * b[0] + a[1] * b[1] for a, b in zip(u, v))
    im = sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(u, v))
    mag = sqrt_hi(Fraction(re * re + im * im, 1 << (4 * P)))
    ru, rv = Fraction(ru, ONE), Fraction(rv, ONE)
    return min(Fraction(1), mag + ru + (1 + ru) * rv)


def product_lower_bound(n, gl_u, gl_v, bits):
    """rigorous lower bound (Fraction >= 0) of min_phi || U - e^{i phi} V || from the input |bits>, or None"""
    a = product_state(n, gl_u, bits)
    b = product_state(n, gl_v, bits)
    if a is None or b is None or a[1] != b[1]:
        return None
    (pa, _), (pb, _) = a, b
    ov = Fraction(1)
    for s, t in zip(pa.q, pb.q):
        o = _overlap_hi(s, t)
        ov = Fraction(-((-o.numerator * ov.numerator << 200) // (o.denominator * ov.denominator)), 1 << 200) if o else Fraction(0)
        if ov == 0:
            break
    ov = min(Fraction(1), ov + pa.delta + pb.delta)
    return sqrt_lo(2 - 2 * ov)


def refute_lower(n, gl_in, gl_out, lossy, budget=60.0, inputs=None):
    """d(IN, OUT) >= d(IN, IN') - d(IN', OUT) with IN' = IN without the multi-qubit gates of the lossy IN-side steps of
    a previous walk.  -> dict(lower=Fraction, input=bits, ...) or None (no positive bound)."""
    drop = set()
    for k, p, ef, ia, ib in lossy:
        if ef < 1e-14:
            continue
        if ib and not ia:
            return None                      # OUT has something IN has not: IN' cannot be built this way
        if not ib:
            drop |= {i for i in ia if len(gl_in[i][1]) >= 2}
    if not drop:
        return None
    gl_p = []
    for i, g in enumerate(gl_in):
        if i not in drop:
            gl_p.append(g)
            continue
        # IN' keeps the 1-qubit (local) part of a dropped controlled phase: cp(l) ~ p(l/2) (x) p(l/2), crz(t) ~ rz(t/2)
        # on the target (what a 0-cx approximation keeps).  Any choice of IN' is sound: both bounds below are rigorous.
        name, ws, cl, prm, cond = g
        if name in ('cp', 'cu1'):
            gl_p += [('p', (ws[0],), (), (prm[0] / 2,), ''), ('p', (ws[1],), (), (prm[0] / 2,), '')]
        elif name == 'crz':
            gl_p.append(('rz', (ws[1],), (), (prm[0] / 2,), ''))
    t0 = time.time()
    try:
        up = walk(n, gl_p, gl_out, None, budget)['bound']
    except WalkFail:
        return None
    best = None
    if inputs is None:
        inputs = [tuple([1] * n), tuple([0] * n), tuple(i % 2 for i in range(n)), tuple((i + 1) % 2 for i in range(n)),
                  tuple(['+'] * n), tuple([0] + ['+'] * (n - 1)), tuple([1] + ['-'] * (n - 1)),
                  tuple(['+'] * (n - 1) + [0])]
    for bits in inputs:
        if time.time() - t0 > budget:
            break
        lb = product_lower_bound(n, gl_in, gl_p, bits)
        if lb is not None and (best is None or lb > best[0]):
            best = (lb, bits, (0, 0))
    # V22 (qoptct.rot.lowerq): the same product inputs with projections instead of snaps, and on the middle part
    # after cutting the common prefix / suffix of IN and IN'.  Only added: the best rigorous bound is kept.
    if best is None or best[0] <= up:
        from .lowerq import common_prefix_suffix, joint_lower
        k0, k1 = common_prefix_suffix(gl_in, gl_p)
        hs = [i for i in range(k0) if len(gl_in[i][1]) == 1 and gl_in[i][0] not in _DIAG1][-3:]
        cuts = [(0, 0)] + [(i, 0) for i in reversed(hs)] + [(k0, 0), (0, k1), (k0, k1)]
        seen = set()
        for cut in cuts:
            if cut in seen:
                continue
            seen.add(cut)
            for bits in inputs:
                if time.time() - t0 > 2 * budget:
                    break
                lb = joint_lower(n, gl_in, gl_p, bits, cut)
                if lb is not None and (best is None or lb > best[0]):
                    best = (lb, bits, cut)
            if best is not None and best[0] > 2 * up:
                break
    if best is None or best[0] <= up:
        return None
    return dict(lower=best[0] - up, input=''.join(map(str, best[1])), dropped=len(drop), d_in_inprime=best[0],
                d_inprime_out=up, cut=best[2])
