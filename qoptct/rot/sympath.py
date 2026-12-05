# SPDX-License-Identifier: Apache-2.0
"""Symbolic-angle path sums (prototype): qoptct.dyadic.core.DPathSum + a symbolic phase part.

Phase of a path term:  2 pi F(x, y) / 2^K  +  Theta(x, y),   Theta = c0 + sum_P  A_P * [P]
where F is the exact Z_{2^K} part of the dyadic engine (multiples pi*p/2^k), every A_P is an exact linear form over
angle atoms (qoptct.rot.angle.Ang: symbols, exact radians, non-dyadic multiples of pi), P runs over F2 polynomials
(ANF, no constant monomial: [P xor 1] = 1 - [P] is folded into c0), and [P] in {0, 1} is the integer value of P.
A_P is kept modulo 2 pi in its pi coefficient only ([P] is an integer, so exp(2 pi i [P]) = 1).

Soundness argument (why nothing can become a false PROVED):
  * the dyadic rules (Elim, HH, omega) are applied only to path variables that occur in NO key P of Theta: such a
    variable enters the summand exactly as in the dyadic engine (Theta does not depend on it), so the rule's identity
    holds pointwise in every other variable and for every value of the symbols (rule D4);
  * the HH substitution z := R is an identity of the summed function (sum_{y,z} (-1)^{y (z + R)} g(z) = 2 g(R)) for
    ANY g, so it is applied to the keys of Theta as well (a key P becomes P[z := R], re-canonicalised);
  * PROVED needs: no path variable left, every wire = its input variable, F constant, Theta has no key, e = 0.
    Then the miter (circuit, then inverse reference) is exp(i (c0 + const F)) * I for EVERY value of every symbol.
Incompleteness: keys that become non-affine are not canonical ([x] + [y] - [x xor y] = 2 [x y]), so an identity can
be missed (answer UNKNOWN, never a wrong PROVED); REFUTED is only given with a confirmed numerical witness.
"""
from fractions import Fraction

from qoptct.dyadic.core import DPathSum, bits, pmul, Blowup, Timeout
from .angle import Ang
from .circuit import inverse

__all__ = ['SymPathSum', 'prove_equal_sym', 'needed_K']

CONST = 0      # the constant monomial (empty product)


class SymPathSum(DPathSum):
    def __init__(self, K, **kw):
        super().__init__(K, **kw)
        self.th = {}            # key (frozenset ANF, no constant monomial) -> Ang (non-zero mod 2 pi)
        self.thc = Ang()        # constant (global) symbolic phase
        self.stats['sym_terms_max'] = 0

    # ---------------------------------------------------------------- symbolic part
    def _vars(self, P):
        m = 0
        for mo in P:
            m |= mo
        return bits(m & self.ymask)

    def _reg(self, P, d):
        for v in self._vars(P):
            c = self.wcnt.get(v, 0) + d
            if c:
                self.wcnt[v] = c
            else:
                del self.wcnt[v]
                self.dirty.add(v)

    def th_add(self, P, A):
        if CONST in P:
            self.thc = self.thc + A
            P = P ^ frozenset([CONST])
            A = -A
        if not P:
            self.thc = self.thc + A
            return
        old = self.th.get(P)
        new = (A if old is None else old + A).mod(2)
        if new.is_zero_phase():
            if old is not None:
                del self.th[P]
                self._reg(P, -1)
            return
        self.th[P] = new
        if old is None:
            self._reg(P, +1)
            if len(self.th) > self.stats['sym_terms_max']:
                self.stats['sym_terms_max'] = len(self.th)

    def sphase(self, qs, A):
        """phase exp(i A [W_q1 xor ... xor W_qk])."""
        P = frozenset()
        for q in qs:
            P = P ^ self.w[q]
        r, rest = A.split_dyadic(self.K - 1)
        if r:
            c = int(r * (1 << (self.K - 1)))
            assert Fraction(c) == r * (1 << (self.K - 1))
            self.add_lift(P, c)
        if rest.c:
            self.th_add(P, rest)

    def subst(self, z, R):
        zb = 1 << z
        hit = [(P, A) for P, A in self.th.items() if any(mo & zb for mo in P)]
        for P, A in hit:
            del self.th[P]
            self._reg(P, -1)
        for P, A in hit:
            r = set()
            for mo in P:
                if mo & zb:
                    for k in pmul(frozenset([mo ^ zb]), R):
                        r ^= {k}
                else:
                    r ^= {mo}
            self.th_add(frozenset(r), A)
        super().subst(z, R)

    def apply(self, prims, reduce_every=64):
        k = 0
        for p in prims:
            t = p[0]
            if t == 'h':
                self.h(p[1])
            elif t == 'x':
                self.xor(p[1], ())
            elif t == 'cx':
                self.xor(p[2], (p[1],))
            elif t == 'swap':
                self.swap(p[1], p[2])
            elif t == 'ph':
                self.sphase(p[1], p[2])
            elif t == 'gph':
                self.thc = self.thc + p[1]
            else:
                raise ValueError(t)
            k += 1
            if reduce_every and k % reduce_every == 0:
                self.reduce()


def needed_K(*prim_lists, kmax_cap=64):
    k = 0
    for prims in prim_lists:
        for p in prims:
            if p[0] == 'ph':
                d = (p[2].pi_coef() % 2).denominator
                if d & (d - 1) == 0:
                    k = max(k, d.bit_length() - 1)
    return max(3, min(k, kmax_cap) + 1)


def prove_equal_sym(n, out_prims, ref_prims, budget_sec=60.0, max_terms=400000):
    """Exact symbolic check: out == exp(i g) ref for every value of every angle atom.
    -> dict(verdict=PROVED|NOT_PROVED|UNKNOWN|INTERNAL, global_phase, stats, why)."""
    import time
    t0 = time.time()
    K = needed_K(out_prims, ref_prims)
    ps = SymPathSum(K, max_terms=max_terms, deadline=t0 + budget_sec)
    xs = []
    for q in range(n):
        v = ps.var('x', 'x%d' % q)
        xs.append(v)
        ps.add_wire(frozenset([1 << v]))
    res = dict(K=K)
    try:
        ps.apply(out_prims)
        ps.reduce()
        ps.apply(inverse(ref_prims))
        ps.reduce()
    except (Blowup, Timeout) as e:
        res.update(verdict='UNKNOWN', why=str(e))
        res['time'] = round(time.time() - t0, 3)
        return res
    res['stats'] = dict(ps.stats, ys_left=len(ps.ys), th_left=len(ps.th), terms_left=len(ps.ph))
    if ps.zero:
        res.update(verdict='INTERNAL', why='path sum identically zero for a unitary miter')
    elif ps.ys:
        res.update(verdict='UNKNOWN', why='%d path variables left (%d in symbolic terms)'
                   % (len(ps.ys), sum(1 for y in ps.ys if y in ps.wcnt)))
    else:
        bad = []
        for q in range(n):
            if ps.w[q] != frozenset([1 << xs[q]]):
                bad.append(('wire', q))
        if any(mo != CONST for mo in ps.ph):
            bad.append(('phase', None))
        if ps.th:
            bad.append(('symbolic-phase', len(ps.th)))
        if ps.e2 != 0:
            bad.append(('norm', ps.e2))
        if bad:
            res.update(verdict='NOT_PROVED', why=bad[:5])
        else:
            c = ps.ph.get(CONST, 0)
            res.update(verdict='PROVED', global_phase=repr(ps.thc + Ang.pi(Fraction(2 * c, 1 << K))))
    res['time'] = round(time.time() - t0, 3)
    return res
