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
TINY_LADDER = (1e-15, 1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6)   # V20: |angle - m pi/4| snapped in
# the bound mode (cost counted exactly); steps above 1e-12 only when the caller allows (tiny_max = its eps)


def pmul(a, b):
    """(i^e1 X^x1 Z^z1)(i^e2 X^x2 Z^z2) = i^(e1+e2+2|z1&x2|) X^(x1^x2) Z^(z1^z2)"""
    x1, z1, e1 = a
    x2, z2, e2 = b
    return (x1 ^ x2, z1 ^ z2, (e1 + e2 + 2 * bin(z1 & x2).count('1')) % 4)


def commute(a, b):
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) % 2 == 0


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

    def pre(self, f, qs=None):
        """C <- g C, f(G) = g^dag G g on the generators:  map_new(P) = map_old(f(P)).
        qs (V20): the qubits of g.  f(G) = G for every generator G of another qubit, so map_new(G) = map_old(G)
        there and only the generators of qs are recomputed (the same result, O(1) images instead of O(n))."""
        if qs is None:
            qs = range(self.n)
        new = [(q, self.image(f((1 << q, 0, 0))), self.image(f((0, 1 << q, 0)))) for q in qs]
        for q, x, z in new:
            self.X[q], self.Z[q] = x, z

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


def _split_sym(th):
    """V20 (one-pass variant): theta = J pi/4 + rest with rest in [-pi/8, pi/8) (formal for the pi coefficient, from the
    float value when there is a radian atom), k = J mod 4 (exp(-i pi P) = -I is a global phase).  Exact for any J;
    symmetric so that a tiny angle of EITHER sign has no Clifford part (a rotation by -1e-12 is not 3 pi/4 + ...)."""
    import math
    if 'rad' in th.c:
        v = float(th.c['rad'] + th.pi_coef() * Fraction(math.pi))
        J = int(math.floor(v / (math.pi / 4) + 0.5))
    else:
        J = int(math.floor(4 * th.pi_coef() + Fraction(1, 2)))     # rest: pi coefficient in [-1/8, 1/8), stable
    return J % 4, th - Ang.pi(Fraction(J, 4))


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
            F.pre(_gate_conj(t, (p[1],)), (p[1],))
        elif t in ('cx', 'swap'):
            F.pre(_gate_conj(t, (p[1], p[2])), (p[1], p[2]))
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


def _snap_tiny(rots, tiny):
    """V20: replace a NUMERIC angle t (only pi and rad parts) by m pi/4 when |t - m pi/4| <= tiny (float test only
    chooses), e.g. the rotations of pi/2^60 that a compiler drops.  Same cost rule as _snap_rad: the rigorous |t - t'|
    (qoptct.rot.rigorous.ang_abs_upper) is added to the returned err."""
    import math
    from .rigorous import ang_abs_upper
    err = Fraction(0)
    out = []
    for P, th in rots:
        if th.c and set(th.c) <= {'pi', 'rad'}:
            v = float(th.value())
            m = round(v / (math.pi / 4))
            new = Ang.pi(Fraction(m, 4))
            if abs(v - m * math.pi / 4) <= tiny and th != new:
                err += ang_abs_upper(th - new)
                th = new
        out.append((P, th))
    return out, err


def _canon(F, rots, max_rounds=10000, snap_tol=None, tiny_tol=None, split=None):
    """merge / extract Clifford parts until stable.  -> (rotation list, err) or (None, err) (gave up).  err = 0 unless
    snap_tol is given (approximate normal form, see _snap_rad)."""
    rots = list(rots)
    err = Fraction(0)
    for _ in range(max_rounds):
        if snap_tol is not None:
            rots, e = _snap_rad(rots, snap_tol)
            err += e
        if tiny_tol is not None:
            rots, e = _snap_tiny(rots, tiny_tol)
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
            k, rest = (split or _split)(th)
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


def frame_stream(n, prims, snap_tol=None, tiny_tol=None):
    """V20: the same exact form U = e^{ig} C R_m ... R_1 as frame_of + _canon, built in ONE pass (for 21..100 qubits
    and thousands of phases, where the restarting loop of _canon is too slow).  Every step is an identity:
      a new rotation R = exp(-i t P) is the leftmost factor of W;  it is merged with the last rotation about the same P
      when every rotation after that one commutes with P (then the merged rotation may stand leftmost);
      t = k pi/4 + rest (_split_sym): R = K exp(-i rest P) with K = exp(-i k pi/4 P) Clifford and leftmost, so C <- C K
      (Frame.post, no other rotation is conjugated);  rest == 0 -> nothing is appended.
    -> (Frame, rotations in time order, err) ; err as in _snap_rad (0 without snap_tol)."""
    F = Frame(n)
    L = []
    err = Fraction(0)
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            F.pre(_gate_conj(t, (p[1],)), (p[1],))
            continue
        if t in ('cx', 'swap'):
            F.pre(_gate_conj(t, (p[1], p[2])), (p[1], p[2]))
            continue
        if t == 'gph':
            continue
        if t != 'ph':
            raise ValueError(t)
        m = 0
        for q in p[1]:
            m ^= 1 << q
        if not m:
            continue
        P, th = _positive(F.image(herm(0, m)), p[2].scale(Fraction(1, 2)))
        j = len(L) - 1
        while j >= 0:
            if L[j][0] == P:
                break
            if not commute(L[j][0], P):
                j = -1
                break
            j -= 1
        if j >= 0:
            th = L[j][1] + th
            del L[j]
        if snap_tol is not None:
            snapped, e = _snap_rad([(P, th)], snap_tol)
            th = snapped[0][1]
            err += e
        if tiny_tol is not None:
            snapped, e = _snap_tiny([(P, th)], tiny_tol)
            th = snapped[0][1]
            err += e
        k, rest = _split_sym(th)
        if k:
            F.post(lambda Q, P=P, k=k: conj_rot(Q, P, k))
        if rest.c:
            L.append((P, rest))
    return F, L, err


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


def _foata(rots):
    """V20: the Cartier-Foata normal form of the trace (unique for the trace, like _lex, but O(m^2 / 64) with numpy):
    depth(j) = 1 + max depth(i) over earlier i whose Pauli anticommutes with P_j; output sorted by (depth, key).
    Rotations of equal depth pairwise commute (an anticommuting earlier one has a smaller depth), so the sorted list
    is the same operator."""
    import numpy as np
    m = len(rots)
    if m == 0:
        return []
    nb = max(max(P[0].bit_length(), P[1].bit_length()) for P, _ in rots)
    W = max(1, (nb + 63) // 64)
    mask = (1 << 64) - 1
    X = np.array([[(P[0] >> (64 * w)) & mask for w in range(W)] for P, _ in rots], dtype=np.uint64)
    Z = np.array([[(P[1] >> (64 * w)) & mask for w in range(W)] for P, _ in rots], dtype=np.uint64)
    depth = np.zeros(m, dtype=np.int64)
    for j in range(m):
        if j:
            par = (np.bitwise_count(X[:j] & Z[j]).sum(axis=1) + np.bitwise_count(Z[:j] & X[j]).sum(axis=1)) & 1
            d = depth[:j][par == 1]
            depth[j] = 1 + (int(d.max()) if d.size else 0)
        else:
            depth[j] = 1
    order = sorted(range(m), key=lambda j: (int(depth[j]), _key(rots[j])))
    return [rots[j] for j in order]


def normal_form(n, prims, snap_tol=None, fast=False, tiny_tol=None):
    """-> (frame key, canonical rotation list, err) or None.  err (Fraction) bounds min_phi ||U - e^{i phi} NF||
    (0 for the exact normal form, snap_tol=None).  fast=True (V20): frame_stream + _canon + _foata -- another exact
    form; two circuits are compared only with the same variant."""
    if fast:
        F, rots, err0 = frame_stream(n, prims, snap_tol, tiny_tol)
        rots, err = _canon(F, rots, snap_tol=snap_tol, tiny_tol=tiny_tol, split=_split_sym)
        if rots is None:
            return None
        return F.key(), [(r[0], r[1]) for r in _foata(rots)], err0 + err
    F, rots = frame_of(n, prims)
    rots, err = _canon(F, rots, snap_tol=snap_tol)
    if rots is None:
        return None
    return F.key(), [(r[0], r[1]) for r in _lex(rots)], err


def prove_frame(n, out_prims, ref_prims, max_rotations=3000, with_bound=False, max_rotations_fast=60000,
                tiny_max=None):
    """OUT == e^{i phi} REF for every value of every symbol?  -> dict(verdict=PROVED|UNKNOWN, method, why).
    with_bound=True: when the normal forms have the same Clifford and the same Pauli rotations in the same order but
    some angles differ (numerically), verdict PROVED_UP_TO_BOUND with a rigorous extra_bound (Fraction) on
    min_phi ||OUT - e^{i phi} REF||.
    V20: first the one-pass variant (normal_form fast=True, up to max_rotations_fast phases), then -- if that did not
    prove it -- the original variant (up to max_rotations phases).  Both are exact; a proof needs equal forms of the
    SAME variant."""
    nph = max(sum(1 for q in p if q[0] == 'ph') for p in (out_prims, ref_prims))
    r = None
    if nph <= max_rotations_fast:
        r = _prove_frame_variant(n, out_prims, ref_prims, with_bound, True)
        if r['verdict'] in ('PROVED', 'PROVED_UP_TO_BOUND'):
            return r
        if with_bound:      # V20: compilers drop rotations by tiny angles (pi/2^60): retry with them snapped
            for tiny in (t for t in TINY_LADDER if t <= max(1e-12, tiny_max or 0)):
                rt = _prove_frame_variant(n, out_prims, ref_prims, with_bound, True, tiny, snap=tiny)
                if rt['verdict'] in ('PROVED', 'PROVED_UP_TO_BOUND'):
                    rt['tiny_tol'] = tiny
                    return rt
    if nph > max_rotations:
        return r or dict(verdict='UNKNOWN', method='pauli-frame', why='too many phases', time=0.0)
    r2 = _prove_frame_variant(n, out_prims, ref_prims, with_bound, False)
    if r is not None and r2['verdict'] not in ('PROVED', 'PROVED_UP_TO_BOUND'):
        r2['why'] = 'one-pass: %s; original: %s' % (r.get('why'), r2.get('why'))
        r2['time'] = round(r2.get('time', 0) + r.get('time', 0), 3)
    return r2


def _prove_frame_variant(n, out_prims, ref_prims, with_bound, fast, tiny_tol=None, snap=None):
    import time
    t0 = time.time()
    tol = (snap or 1e-10) if with_bound else None
    assert tiny_tol is None or (with_bound and fast)
    a = normal_form(n, out_prims, tol, fast, tiny_tol)
    b = normal_form(n, ref_prims, tol, fast, tiny_tol)
    t = round(time.time() - t0, 3)
    if a is None or b is None:
        return dict(verdict='UNKNOWN', method='pauli-frame', why='normal form not reached', time=t)
    if a[0] != b[0]:
        return dict(verdict='UNKNOWN', method='pauli-frame', why='different Clifford frames', time=t)
    if len(a[1]) != len(b[1]) or any(x[0] != y[0] for x, y in zip(a[1], b[1])):
        return dict(verdict='UNKNOWN', method='pauli-frame', why='different rotation lists (%d, %d)'
                    % (len(a[1]), len(b[1])), time=t)
    if all(x[1] == y[1] for x, y in zip(a[1], b[1])) and not a[2] and not b[2]:
        return dict(verdict='PROVED', method='pauli-frame', variant='1pass' if fast else 'original', rotations=len(a[1]),
                    time=t, global_phase=None)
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
    return dict(verdict='PROVED_UP_TO_BOUND', method='pauli-frame+angle-bound', variant='1pass' if fast else 'original',
                rotations=len(a[1]), time=t,
                extra_bound=bound, global_phase=None)
