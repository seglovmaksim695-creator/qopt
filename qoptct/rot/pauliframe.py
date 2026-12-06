# SPDX-License-Identifier: Apache-2.0
"""Pauli-frame normal form: an exact equivalence check for circuits with symbolic angles whose H / CX skeleton was
rewritten by Clifford identities (e.g. outputs of Qiskit O3: resynthesised one-qubit runs, removed CX pairs).

Every circuit of primitives (h, x, cx, swap, ph, gph; qoptct.rot.circuit) is written EXACTLY as
        U = e^{i g} C W,    W = R_m ... R_1,    R_j = exp(-i theta_j P_j)
with C a Clifford (kept as its conjugation map P -> C^dag P C on the generators X_q, Z_q, with exact phases i^e),
P_j Hermitian Pauli strings and theta_j exact angles (qoptct.rot.angle.Ang).  Facts used (all exact):
  ph(qs, A) = exp(iA[L]) = e^{iA/2} exp(-i (A/2) Z_qs)  ([L] = (1 - Z_qs)/2);
  R C = C (C^dag R C) and C^dag exp(-i t Z) C = exp(-i t C^dag Z C);
  for a Clifford angle t = k pi/4 the rotation is a Clifford K and is moved into C:  R_j K = K (K^dag R_j K),
  K^dag Q K = Q if [Q, P] = 0, else Q exp(-2itP) = Q (cos 2t - i sin 2t P);
  exp(-i t P) exp(-i u P) = exp(-i (t+u) P); rotations about commuting Paulis commute; exp(-i(t + pi)P) = -exp(-itP).
Normal form: merge rotations about the same Pauli across commuting ones, move Clifford rotations into C, drop
rotations equal to +-I, then the lexicographically least order of the commutation trace (unique for a trace).
Equal normal forms => U_1 = e^{i phi} U_2 (sound for every value of every symbol).  Different => no conclusion.
"""
from fractions import Fraction

from .angle import Ang

__all__ = ['normal_form', 'prove_frame']


def pmul(a, b):
    """(i^e1 X^x1 Z^z1)(i^e2 X^x2 Z^z2) = i^(e1+e2+2|z1&x2|) X^(x1^x2) Z^(z1^z2)"""
    x1, z1, e1 = a
    x2, z2, e2 = b
    return (x1 ^ x2, z1 ^ z2, (e1 + e2 + 2 * bin(z1 & x2).count('1')) % 4)


def commute(a, b):
    return (bin(a[0] & b[1]).count('1') + bin(a[1] & b[0]).count('1')) % 2 == 0


def sign_of(p):
    """Hermitian p = s * i^|x&z| X^x Z^z  ->  s (+1 / -1)"""
    d = (p[2] - bin(p[0] & p[1]).count('1')) % 4
    if d == 0:
        return 1
    if d == 2:
        return -1
    raise AssertionError('internal error: Pauli string is not Hermitian')


def herm(x, z, s=1):
    return (x, z, (bin(x & z).count('1') + (0 if s > 0 else 2)) % 4)


def conj_rot(Q, P, k):
    """K^dag Q K for K = exp(-i k pi/4 P) (P Hermitian, positive form), k in 0..3"""
    if k % 4 == 0 or commute(Q, P):
        return Q
    if k % 4 == 2:
        return (Q[0], Q[1], (Q[2] + 2) % 4)
    r = pmul(Q, P)
    return (r[0], r[1], (r[2] + (3 if k % 4 == 1 else 1)) % 4)


class Frame:
    """The conjugation map P -> C^dag P C of a Clifford C, on the generators X_q, Z_q."""

    def __init__(self, n):
        self.n = n
        self.X = [(1 << q, 0, 0) for q in range(n)]
        self.Z = [(0, 1 << q, 0) for q in range(n)]

    def image(self, p):
        x, z, e = p
        r = (0, 0, e)
        q = 0
        while x >> q:
            if (x >> q) & 1:
                r = pmul(r, self.X[q])
            q += 1
        q = 0
        while z >> q:
            if (z >> q) & 1:
                r = pmul(r, self.Z[q])
            q += 1
        return r

    def pre(self, f):
        """C <- g C, f(G) = g^dag G g on the generators:  map_new(P) = map_old(f(P))"""
        X = [self.image(f((1 << q, 0, 0))) for q in range(self.n)]
        Z = [self.image(f((0, 1 << q, 0))) for q in range(self.n)]
        self.X, self.Z = X, Z

    def post(self, f):
        """C <- C K, f(Q) = K^dag Q K:  map_new(P) = f(map_old(P))"""
        self.X = [f(p) for p in self.X]
        self.Z = [f(p) for p in self.Z]

    def key(self):
        return tuple(self.X), tuple(self.Z)


def _gate_conj(name, qs):
    """g^dag G g for a generator G of one qubit (Pauli as (x, z, e))."""
    if name == 'h':
        q = 1 << qs[0]

        def f(G):
            x, z, e = G
            if x == q:
                return (0, q, 0)
            if z == q:
                return (q, 0, 0)
            return G
    elif name == 'x':
        q = 1 << qs[0]

        def f(G):
            return (G[0], G[1], (G[2] + 2) % 4) if G[1] == q else G
    elif name == 'cx':
        c, t = 1 << qs[0], 1 << qs[1]

        def f(G):
            if G[0] == c:
                return (c | t, 0, 0)
            if G[1] == t:
                return (0, c | t, 0)
            return G
    elif name == 'swap':
        a, b = 1 << qs[0], 1 << qs[1]

        def f(G):
            sw = {a: b, b: a}
            return (sw.get(G[0], G[0]), sw.get(G[1], G[1]), G[2])
    else:
        raise ValueError(name)
    return f


def _split(th):
    """theta (Ang) -> (k, rest): theta = k pi/4 + rest (mod pi), k in 0..3.  Exact for ANY choice of k (the identity
    is formal); the choice only makes the form canonical:
      no radian atom: the pi coefficient of rest is in [0, 1/4) (formal);
      with a radian atom: k and the multiple of pi are chosen from the float value of the numeric part, so that rest is
      numerically in [0, pi/4) -- two angles that are numerically equal but written with different atoms (a foreign
      float snapped to another combination) then get the same Clifford part."""
    if 'rad' in th.c:
        import math
        v = th.c['rad'] + th.pi_coef() * Fraction(math.pi)       # float-precision estimate (choice only)
        v = float(v)
        m = math.floor(v / math.pi)
        k = int(math.floor((v - m * math.pi) / (math.pi / 4)))
        k = min(max(k, 0), 3)
        rest = th - Ang.pi(m + Fraction(k, 4))
        return k, rest
    c = th.pi_coef() % 1
    k = int(c * 4)
    d = dict(th.c)
    rest_c = c - Fraction(k, 4)
    if rest_c:
        d['pi'] = rest_c
    else:
        d.pop('pi', None)
    return k, Ang(d)


def _positive(P, th):
    s = sign_of(P)
    return herm(P[0], P[1]), (th if s > 0 else -th)


def frame_of(n, prims):
    """-> (Frame, rotations [(P, theta)] in time order) with U = e^{ig} C R_m ... R_1 (see module doc)."""
    F = Frame(n)
    rots = []
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            F.pre(_gate_conj(t, (p[1],)))
        elif t in ('cx', 'swap'):
            F.pre(_gate_conj(t, (p[1], p[2])))
        elif t == 'gph':
            continue
        elif t == 'ph':
            m = 0
            for q in p[1]:
                m ^= 1 << q
            if not m:
                continue
            P, th = _positive(F.image(herm(0, m)), p[2].scale(Fraction(1, 2)))
            rots.append((P, th))
        else:
            raise ValueError(t)
    return F, rots


def _snap_rad(rots, tol):
    """Replace the radian part r of an angle by m pi/4 when |r - m pi/4| <= tol (float test only chooses).  Changes the
    operator: ||exp(-i t P) - exp(-i t' P)|| = 2|sin((t - t')/2)| <= |t - t'|; the rigorous sum is returned."""
    import math
    from .rigorous import ang_abs_upper
    err = Fraction(0)
    out = []
    for P, th in rots:
        r = th.c.get('rad')
        if r:
            m = round(float(r) / (math.pi / 4))
            if abs(float(r) - m * math.pi / 4) <= tol:
                d = dict(th.c)
                del d['rad']
                new = Ang(d) + Ang.pi(Fraction(m, 4))
                err += ang_abs_upper(th - new)
                th = new
        out.append((P, th))
    return out, err


def _canon(F, rots, max_rounds=10000, snap_tol=None):
    """merge / extract Clifford parts until stable.  -> (rotation list, err) or (None, err) (gave up).  err = 0 unless
    snap_tol is given (approximate normal form, see _snap_rad)."""
    rots = list(rots)
    err = Fraction(0)
    for _ in range(max_rounds):
        if snap_tol is not None:
            rots, e = _snap_rad(rots, snap_tol)
            err += e
        L = []
        for P, th in rots:
            j = len(L) - 1
            while j >= 0:
                if L[j][0] == P:
                    L[j] = (P, L[j][1] + th)
                    break
                if not commute(L[j][0], P):
                    j = -1
                    break
                j -= 1
            if j < 0:
                L.append((P, th))
        changed = len(L) != len(rots)
        for i, (P, th) in enumerate(L):
            k, rest = _split(th)
            if k or rest != th:
                # exp(-i th P) = exp(-i rest P) K, K = exp(-i k pi/4 P) Clifford: move K to the end of W and into C
                f = (lambda Q, P=P, k=k: conj_rot(Q, P, k))
                later = [_positive(f(Q), u) for Q, u in L[i + 1:]]
                F.post(f)
                L = L[:i] + ([(P, rest)] if rest.c else []) + later
                changed = True
                break
            if not th.c:
                L = L[:i] + L[i + 1:]
                changed = True
                break
        rots = L
        if not changed:
            if snap_tol is not None:
                rots2, e = _snap_rad(rots, snap_tol)
                if e or rots2 != rots:
                    rots, err = rots2, err + e
                    continue
            return rots, err
    return None, err


def _key(r):
    P, th = r
    return (P[0], P[1], tuple(sorted((k, v.numerator, v.denominator) for k, v in th.c.items())))


def _lex(rots):
    """lexicographically least linear extension of the anticommutation order (canonical for the trace)"""
    n = len(rots)
    preds = [[i for i in range(j) if not commute(rots[i][0], rots[j][0])] for j in range(n)]
    done = [False] * n
    out = []
    for _ in range(n):
        best = None
        for j in range(n):
            if not done[j] and all(done[i] for i in preds[j]):
                if best is None or _key(rots[j]) < _key(rots[best]):
                    best = j
        done[best] = True
        out.append(rots[best])
    return out


def normal_form(n, prims, snap_tol=None):
    """-> (frame key, canonical rotation list, err) or None.  err (Fraction) bounds min_phi ||U - e^{i phi} NF||
    (0 for the exact normal form, snap_tol=None)."""
    F, rots = frame_of(n, prims)
    rots, err = _canon(F, rots, snap_tol=snap_tol)
    if rots is None:
        return None
    return F.key(), [(r[0], r[1]) for r in _lex(rots)], err


def prove_frame(n, out_prims, ref_prims, max_rotations=3000, with_bound=False):
    """OUT == e^{i phi} REF for every value of every symbol?  -> dict(verdict=PROVED|UNKNOWN, method, why).
    with_bound=True: when the normal forms have the same Clifford and the same Pauli rotations in the same order but
    some angles differ (numerically), verdict PROVED_UP_TO_BOUND with a rigorous extra_bound (Fraction) on
    min_phi ||OUT - e^{i phi} REF||."""
    import time
    t0 = time.time()
    for p in (out_prims, ref_prims):
        if sum(1 for q in p if q[0] == 'ph') > max_rotations:
            return dict(verdict='UNKNOWN', method='pauli-frame', why='too many phases', time=0.0)
    tol = 1e-10 if with_bound else None
    a = normal_form(n, out_prims, tol)
    b = normal_form(n, ref_prims, tol)
    t = round(time.time() - t0, 3)
    if a is None or b is None:
        return dict(verdict='UNKNOWN', method='pauli-frame', why='normal form not reached', time=t)
    if a[0] != b[0]:
        return dict(verdict='UNKNOWN', method='pauli-frame', why='different Clifford frames', time=t)
    if len(a[1]) != len(b[1]) or any(x[0] != y[0] for x, y in zip(a[1], b[1])):
        return dict(verdict='UNKNOWN', method='pauli-frame', why='different rotation lists (%d, %d)'
                    % (len(a[1]), len(b[1])), time=t)
    if all(x[1] == y[1] for x, y in zip(a[1], b[1])) and not a[2] and not b[2]:
        return dict(verdict='PROVED', method='pauli-frame', rotations=len(a[1]), time=t, global_phase=None)
    if not with_bound:
        return dict(verdict='UNKNOWN', method='pauli-frame', why='same Pauli rotations, different angles', time=t)
    # Same Clifford C and the same Pauli rotations in the same order; only angles differ:
    #   || C prod exp(-i s_j P_j) - e^{i phi} C prod exp(-i t_j P_j) ||  <=  sum_j 2|sin((s_j - t_j)/2)|
    #                                                                     <=  sum_j |s_j - t_j - k_j pi|
    # (unitary invariance + triangle inequality; exp(-i(t + k pi)P) = (-1)^k exp(-i t P); any integer k_j).
    import math
    from .rigorous import NotNumeric, ang_abs_upper
    bound = a[2] + b[2]                 # costs of the approximate normal forms (_snap_rad), rigorous
    for x, y in zip(a[1], b[1]):
        d = x[1] - y[1]
        if not d.c:
            continue
        if not set(d.c) <= {'pi', 'rad'}:
            return dict(verdict='UNKNOWN', method='pauli-frame', why='angles differ in a parameter', time=t)
        k = round(d.value() / math.pi)
        try:
            bound += ang_abs_upper(d - Ang.pi(k))
        except NotNumeric:          # pragma: no cover (checked above)
            return dict(verdict='UNKNOWN', method='pauli-frame', why='non-numeric angle difference', time=t)
    return dict(verdict='PROVED_UP_TO_BOUND', method='pauli-frame+angle-bound', rotations=len(a[1]), time=t,
                extra_bound=bound, global_phase=None)
