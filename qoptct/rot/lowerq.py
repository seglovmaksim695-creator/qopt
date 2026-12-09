# SPDX-License-Identifier: Apache-2.0
"""V22: rigorous LOWER bounds of  min_phi || U - e^{i phi} V ||  (operator norm) for two circuits that differ in a few
small controlled phases, where the product-state bound of skelwalk (V21) gives nothing.

Two exact facts are added to skelwalk.product_lower_bound.

1. Common prefix / suffix.  If U = S X E and V = S X' E (the same gate lists S, E), then
   ||U - e^{i phi} V|| = ||X - e^{i phi} X'||  (unitary invariance).  So the entangling prefix of qftentangled (h + cx chain)
   can be cut away and the rest is run on a product input.

2. Projection instead of snapping.  The V21 tracker replaces a qubit that is only CLOSE to a basis state |c> by |c> and
   pays the norm of the change (additive).  Here, when the rest of THIS circuit touches qubit k only with gates that keep
   Z_k (diagonal 1-qubit gates, diagonal 2-qubit gates, controls), the tracked state is projected: P_c on k.  Exact
   bookkeeping: with P the product of the projectors used by either side (same bits),
        <u|v> = <P u|P v> + <(1-P) u|(1-P) v>                (P a projector: the cross terms vanish)
        |<u|v>| <= |<P u|P v>| + sqrt(1 - ||P u||^2) sqrt(1 - ||P v||^2),
   P v_final = F (P v_t) because the rest F of the circuit commutes with P_c on k, and ||P v|| is the product of the
   projected amplitudes |v_k[c]| (kept as a rigorous interval [W_lo, W_hi]).  So a deviation beta of qubit k costs
   ~beta^2 / 2 in the overlap (a factor), instead of beta (a sum) -- the deviation is the signal, not a loss.
   Additive snaps (V21) are kept: ||P v - T_v|| <= delta_v for the tracked object T_v.
   Then  min_phi ||(U - e^{i phi} V) psi||  >=  sqrt(2 - 2 |<U psi|V psi>|)  is a rigorous lower bound of the distance.
Every number is an integer ball / interval with outward rounding (the balls of skelwalk / blockcert); floats are not used.
"""
from fractions import Fraction

from . import blockcert as bc
from .blockcert import ONE, P
from .rigorous import sqrt_hi, sqrt_lo
from .skelwalk import _DIAG1, _SKIP, _PS, _overlap_hi

__all__ = ['joint_lower', 'common_prefix_suffix', 'z_last']

_DIAG2 = {'cp', 'cu1', 'cz', 'crz', 'rzz'}
_CTRL0 = {'cx', 'cy', 'ch', 'crx', 'cry', 'csx'}         # controlled on the FIRST wire, not diagonal on the second


def _keeps_z(name, ws, w):
    """True if the gate (library name, wires) commutes with Z on wire w (w in ws)"""
    if len(ws) == 1:
        return name in _DIAG1 or name == 'id'
    if len(ws) == 2:
        if name in _DIAG2:
            return True
        return name in _CTRL0 and ws[0] == w
    return False


def _mapped(gl, n):
    """standard-reader gate list -> ([(name, logical wires, params)], final map) with library swaps relabelled away;
    None for classical bits / conditions."""
    m = list(range(n))
    out = []
    for name, ws, cl, prm, cond in gl:
        if cl or cond:
            return None
        if name in _SKIP:
            continue
        if name == 'swap':
            a, b = ws
            m[a], m[b] = m[b], m[a]
            continue
        out.append((name, tuple(m[x] for x in ws), prm))
    return out, tuple(m)


def z_last(lst, n):
    """per wire: index of the last gate of lst that does NOT keep Z on that wire (-1 if none)"""
    last = [-1] * n
    for i, (name, ws, _) in enumerate(lst):
        for w in ws:
            if not _keeps_z(name, ws, w):
                last[w] = i
    return last


class _PT(_PS):
    """product-state tracker with projections (see the module text).  W = [lo, hi] of ||P_own T||, proj = {wire: bit}."""

    def __init__(self, bits, zl, minor_max):
        super().__init__(bits)
        self.zl = zl
        self.idx = 0
        self.wlo = Fraction(1)
        self.whi = Fraction(1)
        self.proj = {}
        self.minor_max = minor_max
        self.allow_proj = False

    def apply2(self, name, ws, prm):
        """the V21 rules first (additive snaps only, nothing is changed when they fail); projections only if needed"""
        self.allow_proj = False
        if super().apply2(name, ws, prm):
            return True
        self.allow_proj = True
        try:
            return super().apply2(name, ws, prm)
        finally:
            self.allow_proj = False

    def need_basis(self, w):
        b = super().need_basis(w)
        if b is not None or not self.allow_proj:
            return b
        if self.zl[w] >= self.idx:          # a later gate (or this one) of this circuit does not keep Z on w
            return None
        st = self.q[w]
        v, r = st[1], st[2]
        m2 = [Fraction(e[0] * e[0] + e[1] * e[1], 1 << (2 * P)) for e in v]
        bit = 0 if m2[0] >= m2[1] else 1
        if m2[1 - bit] > self.minor_max:
            return None
        rr = Fraction(r, ONE)
        hi = min(Fraction(1), sqrt_hi(m2[bit]) + rr)          # |v_true[bit]| <= |v[bit]| + r
        lo = max(Fraction(0), sqrt_lo(m2[bit]) - rr)
        self.whi = _up(self.whi * hi)
        self.wlo = _dn(self.wlo * lo)
        self.proj[w] = bit
        self.q[w] = ('b', bit)
        return bit


def _up(x):
    x = Fraction(x)
    return Fraction(-((-x.numerator << 200) // x.denominator), 1 << 200)


def _dn(x):
    x = Fraction(x)
    return Fraction((x.numerator << 200) // x.denominator, 1 << 200)


def _track(n, lst, bits, minor_max):
    ps = _PT(bits, z_last(lst, n), minor_max)
    for i, (name, w, prm) in enumerate(lst):
        ps.idx = i
        if len(w) == 1 and name in bc.GATES_1Q:
            ps.apply1(w[0], name, [Fraction(x) for x in prm])
        elif len(w) == 2:
            if not ps.apply2(name, w, prm):
                return None
        else:
            return None
    return ps


def _amp(st, bit):
    """[lo, hi] of |s[bit]| for a 1-qubit tracked state"""
    if st[0] == 'b':
        return (Fraction(1), Fraction(1)) if st[1] == bit else (Fraction(0), Fraction(0))
    v, r = st[1], st[2]
    m2 = Fraction(v[bit][0] ** 2 + v[bit][1] ** 2, 1 << (2 * P))
    rr = Fraction(r, ONE)
    return max(Fraction(0), sqrt_lo(m2) - rr), min(Fraction(1), sqrt_hi(m2) + rr)


def _overlap_bound(pu, pv):
    """upper bound of |<u|v>| for the two finished trackers (module text), or None (projections disagree)"""
    K = dict(pu.proj)
    for w, b in pv.proj.items():
        if K.get(w, b) != b:
            return None
        K[w] = b
    a_lo, a_hi = pu.wlo, pu.whi
    b_lo, b_hi = pv.wlo, pv.whi
    for w, c in K.items():
        if w not in pu.proj:
            lo, hi = _amp(pu.q[w], c)
            a_lo, a_hi = _dn(a_lo * lo), _up(a_hi * hi)
        if w not in pv.proj:
            lo, hi = _amp(pv.q[w], c)
            b_lo, b_hi = _dn(b_lo * lo), _up(b_hi * hi)
    ov = _up(a_hi * b_hi)
    for w in range(len(pu.q)):
        if w in K or ov == 0:
            continue
        ov = _up(ov * _overlap_hi(pu.q[w], pv.q[w]))
    du, dv = pu.delta, pv.delta
    ov += du + dv                                               # |<P u|P v>| <= |<T'u|T'v>| + du + dv
    a = max(Fraction(0), a_lo - du)                             # ||P u|| >= ||T'u|| - du
    b = max(Fraction(0), b_lo - dv)
    cross = _up(sqrt_hi(max(Fraction(0), 1 - a * a)) * sqrt_hi(max(Fraction(0), 1 - b * b)))
    return min(Fraction(1), ov + cross)


def joint_lower(n, gl_u, gl_v, bits, cut=(0, 0), minor_max=Fraction(1, 100)):
    """rigorous lower bound (Fraction >= 0) of min_phi || U - e^{i phi} V || from the input |bits> to the MIDDLE part
    (the first cut[0] and the last cut[1] gates of both lists must be identical: checked here), or None."""
    k0, k1 = cut
    if k0 < 0 or k1 < 0 or k0 + k1 > min(len(gl_u), len(gl_v)):
        return None
    if list(gl_u[:k0]) != list(gl_v[:k0]) or (k1 and list(gl_u[len(gl_u) - k1:]) != list(gl_v[len(gl_v) - k1:])):
        return None
    mu = _mapped(gl_u[k0:len(gl_u) - k1], n)
    mv = _mapped(gl_v[k0:len(gl_v) - k1], n)
    if mu is None or mv is None or mu[1] != mv[1]:
        return None
    pu = _track(n, mu[0], bits, minor_max)
    pv = _track(n, mv[0], bits, minor_max)
    if pu is None or pv is None:
        return None
    ov = _overlap_bound(pu, pv)
    if ov is None:
        return None
    return sqrt_lo(2 - 2 * ov)


def common_prefix_suffix(gl_u, gl_v):
    """lengths of the longest common prefix and suffix (as gate-list entries) of two lists, not overlapping"""
    m = min(len(gl_u), len(gl_v))
    k0 = 0
    while k0 < m and gl_u[k0] == gl_v[k0]:
        k0 += 1
    k1 = 0
    while k1 < m - k0 and gl_u[len(gl_u) - 1 - k1] == gl_v[len(gl_v) - 1 - k1]:
        k1 += 1
    return k0, k1
