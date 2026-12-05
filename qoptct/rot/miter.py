# SPDX-License-Identifier: Apache-2.0
"""Interleaved symbolic miter for qoptct.rot (step 0.10-2): a general exact check for circuits whose H skeleton differs.

The miter V = OUT . REF^dagger is built FROM THE MIDDLE (as the alternating scheme of QCEC, Burgholzer-Wille):
    V_0 = I,     V_k = o_k . V_{k-1} . r_k^dagger
gate o_k of OUT is applied on the OUTPUT side of the path sum (the usual path-sum step), gate r_k of REF is inverted and
applied on the INPUT side.  When the two circuits agree locally, V stays close to the identity and the path sum stays
small; matching rotations cancel at once instead of hiding path variables inside symbolic keys (R1 FAILS F1).

Input-side operations, exact (V |x> = sum_y w^F(x,y) |W(x,y)>, the input bit of qubit q is the variable inp[q]):
    V . X_q        : inp[q] := v xor 1 (substitution of the old input variable by a fresh input variable v)
    V . CX(c, t)   : inp[t] := v xor inp[c]
    V . SWAP(a, b) : inp[a] <-> inp[b] (renaming)
    V . e^{iA[L]}  : phase A [xor_{q in L} inp[q]] (the phase acts first, on the input bits)
    V . e^{iA}     : global phase A
    V . H_q        : V H |x> = 2^{-1/2} sum_z (-1)^{x_q z} V |x[q := z]>: the old input variable u = inp[q] becomes a path
                     variable (summed), a fresh input variable v is created, F += 2^(K-1) u v, norm exponent -1.
All of them are identities of the represented operator, for every value of every symbol (the symbolic part is
substituted exactly like the dyadic part).  Reduction uses ONLY the three rules of qoptct.dyadic.core (Elim, HH,
omega) under the symbolic side condition of qoptct.rot.sympath (rule D4: a variable occurring in a symbolic key is
never summed); the visiting order is a parameter ('min', 'max', or a seeded random priority) - the order changes
how far the reduction gets, never what a successful normal form means.

PROVED requires the full normal form: no path variable left, every wire equal to its current input variable, the
dyadic phase constant, no symbolic key, norm exponent 0.  Then V = e^{i g} I for every value of every symbol.
Anything else is UNKNOWN (this module never answers NOT EQUAL).

When the reduction is stuck, the symbolic part is rewritten in its canonical Moebius form (exact integer lift
[m1 xor ... xor mL] = sum_S (-2)^(|S|-1) [prod m_S] of every key with at most `lift_cap` lift terms; an identity of
integer-valued functions, so e^{i A [P]} = prod e^{i A c_S [m_S]} with A c_S reduced mod 2 pi) and the reduction is
retried: keys that cancel only in canonical form free their path variables.
"""
import heapq
import random
import time
from fractions import Fraction

from qoptct.dyadic.core import Blowup, Timeout, bits
from .angle import Ang
from .circuit import inverse
from .sympath import SymPathSum, needed_K, CONST

__all__ = ['MiterSum', 'prove_miter', 'schedule']


def _int_lift(P, cap):
    """Exact integer multilinear lift of the F2 polynomial P (no constant monomial) -> {monomial: int} or None."""
    L = {}
    for m in P:
        upd = {}
        for u, cu in L.items():
            k = u | m
            upd[k] = upd.get(k, 0) - 2 * cu
        upd[m] = upd.get(m, 0) + 1
        for k, d in upd.items():
            nv = L.get(k, 0) + d
            if nv:
                L[k] = nv
            else:
                L.pop(k, None)
        if len(L) > cap:
            return None
    return L


class MiterSum(SymPathSum):
    """SymPathSum with input-side gate application (see module docstring)."""

    def __init__(self, K, n, order='min', seed=0, **kw):
        super().__init__(K, **kw)
        self.order = order
        self._rng = random.Random(seed)
        self._prio = {}
        self.inp = []
        for q in range(n):
            v = self._xvar(q)
            self.inp.append(v)
            self.add_wire(frozenset([1 << v]))
        self.stats.update(in_h=0, canon=0)

    def _xvar(self, q):
        v = self.var('x', 'x%d' % q)
        # occurrences of input variables are tracked like path variables (occ, wcnt): an input variable can become
        # a path variable (input-side H) or be substituted (input-side X / CX).  Only variables in self.ys are summed.
        self.ymask |= 1 << v
        return v

    # ---------------------------------------------------------------- input side
    def _sym_or_dyadic(self, P, A):
        """phase exp(i A [P]) for an F2 polynomial P (split into the exact dyadic part and the symbolic rest)."""
        r, rest = A.split_dyadic(self.K - 1)
        if r:
            c = int(r * (1 << (self.K - 1)))
            assert Fraction(c) == r * (1 << (self.K - 1))
            self.add_lift(P, c)
        if rest.c:
            self.th_add(P, rest)

    def in_x(self, q):
        u, v = self.inp[q], self._xvar(q)
        self.subst(u, frozenset([1 << v, CONST]))
        self.inp[q] = v

    def in_cx(self, c, t):
        u, v = self.inp[t], self._xvar(t)
        self.subst(u, frozenset([1 << v, 1 << self.inp[c]]))
        self.inp[t] = v

    def in_swap(self, a, b):
        self.inp[a], self.inp[b] = self.inp[b], self.inp[a]

    def in_phase(self, qs, A):
        P = frozenset()
        for q in qs:
            P = P ^ frozenset([1 << self.inp[q]])
        self._sym_or_dyadic(P, A)

    def in_h(self, q):
        u, v = self.inp[q], self._xvar(q)
        self.kind[u] = 'y'
        self.ys.add(u)
        self.dirty.add(u)
        self.addc((1 << u) | (1 << v), self.N >> 1)
        self.e2 -= 1
        self.inp[q] = v
        self.stats['in_h'] += 1

    def apply_in(self, p):
        """V := V . g for the primitive g (time order: g acts first)."""
        t = p[0]
        if t == 'h':
            self.in_h(p[1])
        elif t == 'x':
            self.in_x(p[1])
        elif t == 'cx':
            self.in_cx(p[1], p[2])
        elif t == 'swap':
            self.in_swap(p[1], p[2])
        elif t == 'ph':
            self.in_phase(p[1], p[2])
        elif t == 'gph':
            self.thc = self.thc + p[1]
        else:
            raise ValueError(t)

    def apply_out(self, p):
        self.apply([p], reduce_every=0)

    # ---------------------------------------------------------------- canonical symbolic part
    def canon_sym(self, lift_cap=256):
        """Rewrite every symbolic key with a small lift in canonical Moebius form; -> number of keys rewritten."""
        k = 0
        for P, A in list(self.th.items()):
            if len(P) == 1:
                continue
            L = _int_lift(P, lift_cap)
            if L is None:
                continue
            del self.th[P]
            self._reg(P, -1)
            for mo, c in L.items():
                self._sym_or_dyadic(frozenset([mo]), A.scale(c))
            k += 1
        self.stats['canon'] += k
        return k

    # ---------------------------------------------------------------- reduction (rules of DPathSum.reduce)
    def _key(self, v):
        if self.order == 'min':
            return v
        if self.order == 'max':
            return -v
        p = self._prio.get(v)
        if p is None:
            p = self._prio[v] = self._rng.random()
        return p

    def reduce(self):
        """The worklist loop of qoptct.dyadic.core.DPathSum.reduce with the SAME rules and side conditions
        (variable not on a wire and in no symbolic key - wcnt counts both -, not frozen); only the visiting order
        is given by self._key.  The rule bodies are the parent's, line for line."""
        N = self.N
        half, q1 = N >> 1, N >> 2
        q3 = 3 * q1
        heap = []
        queued = set()

        def pull():
            d = self.dirty
            self.dirty = set()
            for v in d:
                if v in self.ys and v not in queued:
                    if v in self.frozen:
                        self.dirty.add(v)
                        continue
                    heapq.heappush(heap, (self._key(v), v))
                    queued.add(v)
        pull()
        while heap:
            _, y = heapq.heappop(heap)
            queued.discard(y)
            self._tick()
            if y not in self.ys or y in self.frozen or y in self.wcnt:
                continue
            yb = 1 << y
            terms = self.occ.get(y)
            if not terms:
                self.ys.discard(y)
                self.e2 += 2
                self.stats['elim'] += 1
                pull()
                continue
            cs = [(mo, self.ph[mo]) for mo in terms]
            if all(c == half for _, c in cs):
                Q = frozenset(mo ^ yb for mo, _ in cs)
                if Q == frozenset([0]):
                    self.zero = True
                    return
                cand = self._hh_candidates(Q)
                if not cand:
                    continue
                z = min(cand, key=lambda v: (len(self.occ.get(v, ())), self._key(v)))
                R = Q ^ frozenset([1 << z])
                for mo, c in cs:
                    self.addc(mo, -c)
                self.ys.discard(y)
                self.subst(z, R)
                self.ys.discard(z)
                self.e2 += 2
                self.stats['hh'] += 1
                if y in self.occ or y in self.wcnt:
                    raise AssertionError('HH left the summed variable in place')
                pull()
                continue
            lin = self.ph.get(yb)
            if lin in (q1, q3) and all(c == half for mo, c in cs if mo != yb):
                Q = frozenset(mo ^ yb for mo, _ in cs if mo != yb)
                for mo, c in cs:
                    self.addc(mo, -c)
                self.ys.discard(y)
                if lin == q1:
                    self.addc(0, N >> 3)
                    self.add_lift(Q, q3)
                else:
                    self.addc(0, 7 * (N >> 3))
                    self.add_lift(Q, q1)
                self.e2 += 1
                self.stats['omega'] += 1
                if y in self.occ:
                    raise AssertionError('omega left the summed variable in place')
                pull()
                continue
        self.check_limits()

    def settle(self, rounds=3):
        """reduce; while path variables are left, canonicalise the symbolic part and reduce again."""
        self.reduce()
        for _ in range(rounds):
            if not self.ys or self.zero or not self.th:
                return
            if not self.canon_sym():
                return
            self.dirty |= set(self.ys)
            self.reduce()

    # ---------------------------------------------------------------- verdict
    def normal_form(self):
        """-> (True, global phase Ang) for V = e^{i g} I, else (False, reasons)."""
        bad = []
        if self.zero:
            return False, ['zero']
        if self.ys:
            bad.append('%d path variables left (%d blocked by symbolic keys or wires)'
                       % (len(self.ys), sum(1 for y in self.ys if y in self.wcnt)))
        for q, v in enumerate(self.inp):
            if self.w[q] != frozenset([1 << v]):
                bad.append('wire %d' % q)
                break
        if any(mo != CONST for mo in self.ph):
            bad.append('phase not constant')
        if self.th:
            bad.append('%d symbolic keys' % len(self.th))
        if self.e2 != 0:
            bad.append('norm %d' % self.e2)
        if bad:
            return False, bad
        c = self.ph.get(CONST, 0)
        return True, (self.thc + Ang.pi(Fraction(2 * c, 1 << self.K))).mod(2)


def schedule(out_prims, ref_prims, mode='prop'):
    """Interleaving of the two gate lists: yields ('o', i) / ('r', j).
    'prop': proportional to the number of primitives (QCEC 'proportional');  'h': proportional to the number of H
    gates (the k-th H of OUT next to the k-th H of REF), primitives between H gates proportionally."""
    na, nb = len(out_prims), len(ref_prims)
    if mode == 'prop':
        i = j = 0
        while i < na or j < nb:
            if j >= nb or (i < na and i * nb <= j * na):
                yield 'o', i
                i += 1
            else:
                yield 'r', j
                j += 1
        return
    if mode != 'h':
        raise ValueError(mode)

    def blocks(pr):
        b, cur = [], []
        for k, p in enumerate(pr):
            cur.append(k)
            if p[0] == 'h':
                b.append(cur)
                cur = []
        b.append(cur)
        return b
    ba, bb = blocks(out_prims), blocks(ref_prims)
    ka, kb = len(ba), len(bb)
    i = j = 0
    while i < ka or j < kb:
        if j >= kb or (i < ka and i * kb <= j * ka):
            for k in ba[i]:
                yield 'o', k
            i += 1
        else:
            for k in bb[j]:
                yield 'r', k
            j += 1


def prove_miter(n, out_prims, ref_prims, budget_sec=60.0, max_terms=400000, order='min', mode='prop', seed=0,
                reduce_every=1, phase='global'):
    """Exact check OUT == e^{ig} REF (phase='global') or OUT == REF (phase='exact') for every value of every symbol.
    -> dict(verdict=PROVED|UNKNOWN|INTERNAL, global_phase, why, stats, time)."""
    t0 = time.time()
    K = needed_K(out_prims, ref_prims)
    res = dict(K=K, method='miter-%s-%s' % (mode, order))
    try:
        ps = MiterSum(K, n, order=order, seed=seed, max_terms=max_terms, deadline=t0 + budget_sec)
        k = 0
        for side, i in schedule(out_prims, ref_prims, mode):
            if side == 'o':
                ps.apply_out(out_prims[i])
            else:
                ps.apply_in(inverse([ref_prims[i]])[0])
            k += 1
            if reduce_every and k % reduce_every == 0:
                ps.reduce()
        ps.settle()
    except (Blowup, Timeout) as e:
        res.update(verdict='UNKNOWN', why=str(e), time=round(time.time() - t0, 3))
        return res
    res['stats'] = dict(ps.stats, ys_left=len(ps.ys), th_left=len(ps.th), terms_left=len(ps.ph))
    if ps.zero:
        res.update(verdict='INTERNAL', why='path sum identically zero for a unitary miter')
    else:
        ok, info = ps.normal_form()
        if not ok:
            res.update(verdict='UNKNOWN', why=info)
        elif phase == 'exact' and not info.is_zero_phase():
            res.update(verdict='UNKNOWN', why='equal only up to the global phase %r' % (info,), global_phase=repr(info))
        else:
            res.update(verdict='PROVED', global_phase=repr(info), global_phase_zero=info.is_zero_phase())
    res['time'] = round(time.time() - t0, 3)
    return res
