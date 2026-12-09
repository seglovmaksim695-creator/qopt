# SPDX-License-Identifier: Apache-2.0
"""Independent certificate for 2-qubit block replacement (R6).  Nothing here trusts the synthesiser.

Statement certified (`certify`): the circuit FINAL equals the circuit MID up to a global phase within an operator-norm
distance <= total, where
  * both circuits are given as the gate lists of the STANDARD reader (Qiskit; angles are the doubles it reads, taken as
    exact binary fractions),
  * FINAL is MID with some blocks replaced.  A block is a set of MID gates acting on at most two qubits Q, such that every
    other MID gate between the first and the last member shares no wire with an EARLIER member (so the members can be
    gathered at the last one by commuting them to the right);
    all other gates must be IDENTICAL (name, wires, angles) and in the same order,
  * for every block the 4x4 (or 2x2) matrices of the members (product) and of the new gates are enclosed by interval
    arithmetic on integers (no floating point in the bound) and  min_phase ||U - e^{i phi} V||_op  is bounded above by the
    Frobenius norm of  U - c V  plus  | |c| - 1 |  (c any complex number, here a double estimate of the best phase; the
    bound is valid for every c),
  * total = sum of the block bounds (unitary invariance + triangle inequality; the unchanged gates cost 0).
Gate set of the matrices: id h x y z s sdg t tdg sx sxdg p u1 rz rx ry u u3 u2 cx cz swap.  Anything else inside a block is
refused (`CertError`).
"""
import math
from fractions import Fraction

from .rigorous import PI_HI, PI_LO, SQRT2_HI, SQRT2_LO, cos_sin, down, sqrt_hi, sqrt_lo

__all__ = ['CertError', 'certify', 'block_bound', 'gate_list', 'GATES_1Q', 'GATES_2Q']

P = 160                         # fixed point: value = k / 2^P
ONE = 1 << P
GATES_1Q = {'id', 'h', 'x', 'y', 'z', 's', 'sdg', 't', 'tdg', 'sx', 'sxdg', 'p', 'u1', 'rz', 'rx', 'ry', 'u', 'u3', 'u2'}
GATES_2Q = {'cx', 'cz', 'swap'}
NPARAM = {'p': 1, 'u1': 1, 'rz': 1, 'rx': 1, 'ry': 1, 'u': 3, 'u3': 3, 'u2': 2}


class CertError(ValueError):
    pass


# ---- intervals on integers: (lo, hi) with value in [lo, hi] / 2^P ------------------------------------------------
def _fl(x):                      # Fraction -> int, rounded down
    return (x.numerator << P) // x.denominator


def _ce(x):
    return -((-x.numerator << P) // x.denominator)


def iv(x):
    x = Fraction(x)
    return (_fl(x), _ce(x))


def iv_fr(lo, hi):
    return (_fl(Fraction(lo)), _ce(Fraction(hi)))


def iadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def isub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def ineg(a):
    return (-a[1], -a[0])


def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p) >> P, -((-max(p)) >> P))


# complex interval: (re, im)
def cadd(a, b):
    return (iadd(a[0], b[0]), iadd(a[1], b[1]))


def csub(a, b):
    return (isub(a[0], b[0]), isub(a[1], b[1]))


def cmul(a, b):
    return (isub(imul(a[0], b[0]), imul(a[1], b[1])), iadd(imul(a[0], b[1]), imul(a[1], b[0])))


CZERO = ((0, 0), (0, 0))
CONE = ((ONE, ONE), (0, 0))
CI = ((0, 0), (ONE, ONE))
_cache = {}


def _cs(x):
    """interval cos, sin of the exact Fraction x"""
    k = Fraction(x)
    r = _cache.get(k)
    if r is None:
        c, s = cos_sin(k, k)
        r = (iv_fr(*c), iv_fr(*s))
        if len(_cache) > 20000:
            _cache.clear()
        _cache[k] = r
    return r


def _cs_pi(r):
    """cos, sin of r*pi (r Fraction): interval over [r PI_LO, r PI_HI]"""
    k = ('pi', Fraction(r))
    v = _cache.get(k)
    if v is None:
        a, b = r * PI_LO, r * PI_HI
        c, s = cos_sin(min(a, b), max(a, b))
        v = (iv_fr(*c), iv_fr(*s))
        _cache[k] = v
    return v


def _expi(x):                    # e^{i x}, x exact Fraction (a double)
    c, s = _cs(x)
    return (c, s)


def _scale(a, f):                # complex * exact Fraction
    f = iv(f)
    return (imul(a[0], f), imul(a[1], f))


_S2 = (iv_fr(SQRT2_LO, SQRT2_HI))
_ISQ2 = None


def _isqrt2():
    global _ISQ2
    if _ISQ2 is None:
        # 1/sqrt2 = sqrt2/2
        _ISQ2 = ((_S2[0] >> 1, (_S2[1] + 1) >> 1), (0, 0))
    return _ISQ2


def _mat1(name, prm):
    """2x2 complex interval matrix [[a, b], [c, d]] of a 1-qubit gate with exact Fraction parameters."""
    z, o, i_ = CZERO, CONE, CI
    mi = ((0, 0), (-ONE, -ONE))
    if name == 'id':
        return [[o, z], [z, o]]
    if name == 'x':
        return [[z, o], [o, z]]
    if name == 'y':
        return [[z, mi], [i_, z]]
    if name == 'z':
        return [[o, z], [z, ((-ONE, -ONE), (0, 0))]]
    if name == 'h':
        h = _isqrt2()
        return [[h, h], [h, ((-h[0][1], -h[0][0]), (0, 0))]]
    if name in ('s', 'sdg', 't', 'tdg'):
        r = {'s': Fraction(1, 2), 'sdg': Fraction(-1, 2), 't': Fraction(1, 4), 'tdg': Fraction(-1, 4)}[name]
        c, s = _cs_pi(r)
        return [[o, z], [z, (c, s)]]
    if name in ('sx', 'sxdg'):
        sg = 1 if name == 'sx' else -1
        hf = ONE >> 1
        a = ((hf, hf), (sg * hf, sg * hf))                     # (1 + sg i) / 2
        b = ((hf, hf), (-sg * hf, -sg * hf))                   # (1 - sg i) / 2
        return [[a, b], [b, a]]
    if name in ('p', 'u1'):
        return [[o, z], [z, _expi(prm[0])]]
    if name == 'rz':
        h = Fraction(prm[0]) / 2
        e = _expi(h)
        return [[(e[0], ineg(e[1])), z], [z, e]]
    if name in ('rx', 'ry'):
        h = Fraction(prm[0]) / 2
        c, s = _cs(h)
        cc = (c, (0, 0))
        ss = (s, (0, 0))
        if name == 'ry':
            return [[cc, (ineg(s), (0, 0))], [ss, cc]]
        mis = ((0, 0), ineg(s))                                 # -i sin
        return [[cc, mis], [mis, cc]]
    if name in ('u', 'u3', 'u2'):
        if name == 'u2':
            ph, la = prm
            c, s = _cs_pi(Fraction(1, 4))                       # cos, sin of pi/4
        else:
            th, ph, la = prm
            c, s = _cs(Fraction(th) / 2)
        cc = (c, (0, 0))
        ss = (s, (0, 0))
        eph, ela, epl = _expi(Fraction(ph)), _expi(Fraction(la)), _expi(Fraction(ph) + Fraction(la))
        neg = lambda a: ((ineg(a[0]), ineg(a[1])))
        return [[cc, neg(cmul(ela, ss))], [cmul(eph, ss), cmul(epl, cc)]]
    raise CertError('gate not supported in a block: %s' % name)


# ---- matrices of gate lists on <= 2 local qubits: ball arithmetic ------------------------------------------------
# A "ball" is (M0, r): M0 a dim x dim matrix of exact fixed-point numbers (re, im) (integers, unit 2^-P) and r an integer
# (unit 2^-P) with  ||M - M0||_F <= r  for the TRUE matrix M of the gate list (unitary).  Intervals per entry would grow
# like sqrt(2)^(number of H gates); the ball keeps the growth at (1 + 1e-48) per gate.
def _identity(dim):
    return [[(ONE, 0) if i == j else (0, 0) for j in range(dim)] for i in range(dim)]


def _gate_ball(name, prm):
    """2x2 gate -> (G0 as [[(re,im)]], rho) with ||G - G0||_F <= rho (integers, unit 2^-P)."""
    g = _mat1(name, prm)
    mid, rho = [], 0
    for row in g:
        mr = []
        for e in row:
            re, im = e
            mre, mim = (re[0] + re[1]) >> 1, (im[0] + im[1]) >> 1
            rho += max(re[1] - mre, mre - re[0]) + max(im[1] - mim, mim - im[0]) + 1       # L1 >= L2, +1 for the shift
            mr.append((mre, mim))
        mid.append(mr)
    return mid, rho


def _cm(a, b):
    return ((a[0] * b[0] - a[1] * b[1]) >> P, (a[0] * b[1] + a[1] * b[0]) >> P)


def _apply(ball, nq, name, loc, prm):
    M, r = ball
    dim = 1 << nq
    bit = lambda i: nq - 1 - i
    if len(loc) == 1:
        g, rho = _gate_ball(name, prm)
        rho_emb = rho if nq == 1 else rho * 2            # ||dG (x) I||_F = sqrt(2) ||dG||_F  <= 2 ||dG||_F
        m = 1 << bit(loc[0])
        for rr in range(dim):
            if rr & m:
                continue
            r2 = rr | m
            for j in range(dim):
                a, b = M[rr][j], M[r2][j]
                x, y = _cm(g[0][0], a), _cm(g[0][1], b)
                M[rr][j] = (x[0] + y[0], x[1] + y[1])
                x, y = _cm(g[1][0], a), _cm(g[1][1], b)
                M[r2][j] = (x[0] + y[0], x[1] + y[1])
        # ||G0||_op <= 1 + rho ; truncation of each product to a multiple of 2^-P: <= 2 ulp per entry, 2 comps
        grow = -((-rho * r) >> P) if r else 0
        ball[1] = r + grow + rho_emb + 4 * dim * dim + 2 * rho
        return
    if name == 'cx':
        mc, mt = 1 << bit(loc[0]), 1 << bit(loc[1])
        for rr in range(dim):
            if (rr & mc) and not (rr & mt):
                M[rr], M[rr | mt] = M[rr | mt], M[rr]
    elif name == 'cz':
        m = (1 << bit(loc[0])) | (1 << bit(loc[1]))
        for rr in range(dim):
            if rr & m == m:
                M[rr] = [(-x[0], -x[1]) for x in M[rr]]
    elif name == 'swap':
        ma, mb = 1 << bit(loc[0]), 1 << bit(loc[1])
        for rr in range(dim):
            if (rr & ma) and not (rr & mb):
                r2 = (rr ^ ma) | mb
                M[rr], M[r2] = M[r2], M[rr]
    else:
        raise CertError('2-qubit gate not supported in a block: %s' % name)


def gates_matrix(gates, qubits):
    """gates: list of (name, wires, params) on the wires `qubits` (sorted tuple, 1 or 2) -> ball [M0, r]."""
    nq = len(qubits)
    ball = [_identity(1 << nq), 0]
    for name, ws, prm in gates:
        try:
            loc = tuple(qubits.index(w) for w in ws)
        except ValueError:
            raise CertError('gate %s on wires %s outside the block %s' % (name, ws, qubits))
        if name in GATES_1Q and len(loc) == 1:
            if len(prm) != NPARAM.get(name, 0):
                raise CertError('wrong number of parameters for %s' % name)
            _apply(ball, nq, name, loc, [Fraction(x) for x in prm])
        elif name in GATES_2Q and len(loc) == 2 and loc[0] != loc[1]:
            _apply(ball, nq, name, loc, ())
        else:
            raise CertError('gate not supported in a block: %s on %s' % (name, ws))
    return ball


def _mid_float(e):
    return complex(e[0] / ONE, e[1] / ONE)


def distance_bound(A, B):
    """Rigorous upper bound (Fraction) of min_phi ||U - e^{i phi} V||_op for balls A, B around unitary U, V."""
    (U, ru), (V, rv) = A, B
    dim = len(U)
    # c = tr(V0^dagger U0) / |tr|  to ~2^-100 (any c is valid: the bound below pays | |c|^2 - 1 |)
    tr_r = tr_i = 0
    for i in range(dim):
        for j in range(dim):
            tr_r += V[i][j][0] * U[i][j][0] + V[i][j][1] * U[i][j][1]
            tr_i += V[i][j][0] * U[i][j][1] - V[i][j][1] * U[i][j][0]
    n2 = Fraction(tr_r * tr_r + tr_i * tr_i, 1 << (4 * P))
    if n2 > Fraction(1, 10 ** 6):
        sq = sqrt_lo(n2, 110)
        cr = down(Fraction(tr_r, 1 << (2 * P)) / sq, 110)
        ci = down(Fraction(tr_i, 1 << (2 * P)) / sq, 110)
    else:
        cr, ci = Fraction(1), Fraction(0)
    # V22 (speed, same exact value): c = (a + i b) / 2^110 with integers a, b, so U0 - c V0 is an integer matrix in units
    # 2^-(P + 110) and the sum of squares is an exact integer
    a_, b_ = int(cr * (1 << 110)), int(ci * (1 << 110))
    if Fraction(a_, 1 << 110) != cr or Fraction(b_, 1 << 110) != ci:
        raise CertError('internal: the phase is not a multiple of 2^-110')
    tot_i = 0
    for i in range(dim):
        Ui, Vi = U[i], V[i]
        for j in range(dim):
            (ur, ui), (vr, vi) = Ui[j], Vi[j]
            er = (ur << 110) - (a_ * vr - b_ * vi)
            ei = (ui << 110) - (a_ * vi + b_ * vr)
            tot_i += er * er + ei * ei
    tot = Fraction(tot_i, 1 << (2 * (P + 110)))
    c2 = cr * cr + ci * ci
    cabs_hi = sqrt_hi(c2)
    frob = sqrt_hi(tot) + Fraction(ru, ONE) + cabs_hi * Fraction(rv, ONE) + abs(c2 - 1)
    # V22: the same statement with the OPERATOR norm of U0 - c V0 (rigorous, see op_norm_bound); never larger than frob
    if frob < Fraction(1, 1 << 120):                     # negligible: not worth the work
        return frob
    try:
        op = _op_distance_bound(U, ru, V, rv)
    except Exception:  # noqa: BLE001 -- any failure of the optional tighter bound: keep the Frobenius bound
        op = None
    return frob if op is None or op >= frob else op


_QC = 110                        # the phase c is a pair of multiples of 2^-_QC


def _phase_minimax(U, V):
    """float choice of the phase e^{i phi} that (nearly) minimises ||U - e^{i phi} V||_op: the middle of the shortest arc
    holding the eigenphases of U V^dagger.  Only a CHOICE (any phase gives a valid bound)."""
    import numpy as np
    Uf = np.array([[_mid_float(e) for e in row] for row in U])
    Vf = np.array([[_mid_float(e) for e in row] for row in V])
    ev = np.linalg.eigvals(Uf @ Vf.conj().T)
    th = sorted(float(np.angle(x)) % (2 * math.pi) for x in ev)
    gaps = [(th[(i + 1) % len(th)] - th[i]) % (2 * math.pi) for i in range(len(th))]
    k = max(range(len(th)), key=lambda i: gaps[i])
    if gaps[k] <= 0:
        return 0.0
    start = th[(k + 1) % len(th)]                       # the arc starts after the largest gap ...
    span = 2 * math.pi - gaps[k]                        # ... and covers all eigenphases
    return start + span / 2


def _pd_int(M):
    """True iff the real symmetric INTEGER matrix M is positive definite (all leading principal minors > 0, exact
    fraction-free Bareiss elimination)."""
    n = len(M)
    A = [list(r) for r in M]
    prev = 1
    for k in range(n):
        p = A[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            Ai, Ak = A[i], A[k]
            for j in range(k + 1, n):
                Ai[j] = (Ai[j] * p - Ai[k] * Ak[j]) // prev          # exact division (Bareiss)
        prev = p
    return True


def op_norm2_hi(D):
    """D: square matrix of (re, im) INTEGERS.  -> integer mu with  mu >= lambda_max(D^dagger D) = ||D||_op^2  (same unit,
    squared), or None.  The float eigenvalue only proposes mu; the proof is that mu I - D^dagger D is positive definite,
    checked exactly on the real form [[A, -B], [B, A]] of the Hermitian matrix A + iB."""
    import numpy as np
    d = len(D)
    H = [[None] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            re = im = 0
            for k in range(d):
                a, b = D[k][i], D[k][j]                      # conj(a) * b
                re += a[0] * b[0] + a[1] * b[1]
                im += a[0] * b[1] - a[1] * b[0]
            H[i][j] = (re, im)
    big = max(max(abs(H[i][j][0]), abs(H[i][j][1])) for i in range(d) for j in range(d))
    if big == 0:
        return 0
    s = max(0, big.bit_length() - 60)
    Hf = np.array([[complex(H[i][j][0] >> s, H[i][j][1] >> s) for j in range(d)] for i in range(d)])
    lam = float(np.linalg.eigvalsh((Hf + Hf.conj().T) / 2)[-1])
    lam = max(lam, 0.0)
    for rel in (1e-9, 1e-6, 1e-3):
        mu = (int(lam * (1 + rel)) + 2 + int(big >> s) // 10 ** 9) << s
        M = [[0] * (2 * d) for _ in range(2 * d)]
        for i in range(d):
            for j in range(d):
                a, b = H[i][j]
                a = (mu if i == j else 0) - a
                b = -b
                M[i][j] = a
                M[i + d][j + d] = a
                M[i][j + d] = -b
                M[i + d][j] = b
        if _pd_int(M):
            return mu
    return None


def _op_distance_bound(U, ru, V, rv):
    """rigorous upper bound of min_phi ||U_true - e^{i phi} V_true||_op: ||U0 - c V0||_op (exact integers, op_norm2_hi)
    + rU + |c| rV + | |c|^2 - 1 |  with c ~ e^{i phi_minimax} a pair of multiples of 2^-_QC.  None if not available."""
    phi = _phase_minimax(U, V)
    x, y = Fraction(math.cos(phi)), Fraction(math.sin(phi))
    n2 = x * x + y * y
    sq = sqrt_lo(n2, _QC)
    cr, ci = down(x / sq, _QC), down(y / sq, _QC)
    a, b = int(cr * (1 << _QC)), int(ci * (1 << _QC))   # exact: c = (a + i b) / 2^_QC
    dim = len(U)
    D = [[(U[i][j][0] * (1 << _QC) - (a * V[i][j][0] - b * V[i][j][1]),
           U[i][j][1] * (1 << _QC) - (a * V[i][j][1] + b * V[i][j][0])) for j in range(dim)] for i in range(dim)]
    # speed: keep the top ~64 bits.  D = 2^s D' + E, every component of E in [0, 2^s): ||E||_op <= ||E||_F < 2^s sqrt(2 dim^2)
    big = max(max(abs(x), abs(y)) for row in D for x, y in row)
    s = max(0, big.bit_length() - 64)
    if s:
        D = [[(x >> s, y >> s) for x, y in row] for row in D]
    mu = op_norm2_hi(D)                                  # unit 2^-(P + _QC - s), squared
    if mu is None:
        return None
    c2 = cr * cr + ci * ci
    trunc = Fraction(math.isqrt(2 * dim * dim) + 1, 1) if s else 0
    return ((sqrt_hi(Fraction(mu, 1 << (2 * (P + _QC - s)))) if P + _QC - s >= 0 else sqrt_hi(mu * (1 << (2 * (s - P - _QC)))))
            + trunc * Fraction(1 << s, 1 << (P + _QC)) + Fraction(ru, ONE) + sqrt_hi(c2) * Fraction(rv, ONE) + abs(c2 - 1))


def block_bound(old, new, qubits):
    """old/new: gate lists [(name, wires, params)], qubits: sorted tuple of the block wires -> Fraction bound."""
    return distance_bound(gates_matrix(old, qubits), gates_matrix(new, qubits))


# ---- gate lists of the standard reader ---------------------------------------------------------------------------
def _fingerprint(op, depth=0):
    """Structural text of a NON-library instruction (name, parameters, definition recursively): two wall gates are
    'the same gate' only when this text agrees (the name alone proves nothing)."""
    from .qasm import std_name
    prm = []
    for p in getattr(op, 'params', ()):
        prm.append(repr(p) if not isinstance(p, (int, float)) else repr(float(p)))
    d = getattr(op, 'definition', None) if depth < 8 else None
    body = ''
    if d is not None:
        parts = []
        for ins in d.data:
            o = ins.operation
            parts.append('%s@%s' % (std_name(o) or _fingerprint(o, depth + 1), ','.join(
                str(d.find_bit(q).index) for q in ins.qubits)))
        body = ';'.join(parts) + '|gp=%r' % (d.global_phase,)
    return '%s(%s)/%d{%s}' % (op.name, ','.join(prm), getattr(op, 'num_qubits', 0), body)


def gate_name(op):
    """Name used by the certificate: the library name ONLY for an exact Qiskit library class (rot.qasm.std_name), a
    barrier/measure/... by exact class; any other instruction gets '?<fingerprint>' that is in no gate table."""
    from .qasm import _special_kind, std_name
    return std_name(op) or _special_kind(op) or '?' + _fingerprint(op)


def gate_list(qc):
    """QuantumCircuit (read by Qiskit) -> [(name, qubits, clbits, params(float), condition-repr)].  Names come from the
    CLASS of the instruction (gate_name).  Non-numeric angle -> CertError."""
    out = []
    for ins in qc.data:
        op = ins.operation
        try:
            prm = tuple(float(p) for p in op.params)
        except (TypeError, ValueError):
            raise CertError('non-numeric angle in %s' % op.name)
        cond = getattr(op, 'condition', None)
        out.append((gate_name(op), tuple(qc.find_bit(q).index for q in ins.qubits),
                    tuple(qc.find_bit(c).index for c in ins.clbits), prm, repr(cond) if cond else ''))
    return out


def certify(mid, final, plan, nqubits_mid=None, nqubits_final=None):
    """mid, final: gate lists (see gate_list); plan: [(members, new_len)] with members = sorted indices into mid.
    -> dict(total=Fraction, blocks=[(qubits, bound)]).  Raises CertError when the structure does not hold."""
    if nqubits_mid != nqubits_final:
        raise CertError('different number of qubits')
    is_mem = {}
    for k, (mem, nl) in enumerate(plan):
        if not mem or list(mem) != sorted(set(mem)):
            raise CertError('bad member list')
        for i in mem:
            if i in is_mem or not 0 <= i < len(mid):
                raise CertError('member index twice or out of range')
            is_mem[i] = k
    info = []
    for k, (mem, nl) in enumerate(plan):
        qs = set()
        for i in mem:
            name, w, cl, prm, cond = mid[i]
            if cl or cond or not (name in GATES_1Q or name in GATES_2Q):
                raise CertError('member %d (%s) is not a plain unitary gate of the supported set' % (i, name))
            qs |= set(w)
        if len(qs) > 2:
            raise CertError('block on more than two wires')
        # gathering the members at the last one moves every earlier member to the right across the non-members in
        # between: those must not share a wire with any earlier member (running union W of member wires)
        W = set()
        for i in range(mem[0], mem[-1] + 1):
            if is_mem.get(i) == k:
                W |= set(mid[i][1])
            elif set(mid[i][1]) & W:
                raise CertError('gate %d between the members shares a wire with an earlier member' % i)
        info.append(tuple(sorted(qs)))
    # expected final = mid with members removed and the new block gates inserted at the last member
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
            j += nl
    if j != len(final):
        raise CertError('final has extra gates')
    total = Fraction(0)
    blocks = []
    for k, (mem, nl) in enumerate(plan):
        qs = info[k]
        old = [(mid[i][0], mid[i][1], mid[i][3]) for i in mem]
        new = []
        for g in pieces[k]:
            if g[2] or g[4]:
                raise CertError('classical bits in a new block gate')
            new.append((g[0], g[1], g[3]))
        b = block_bound(old, new, qs)
        blocks.append((qs, b))
        total += b
    return dict(total=total, blocks=blocks)
