# SPDX-License-Identifier: Apache-2.0
"""Dyadic instance interpolation (DESIGN_R1 4.3): exact for EVERY value of up to 3 parameters.

Lemma.  Let every occurrence of the parameter t in the primitive forms of OUT and REF have a rational coefficient
c_i, let q be the lcm of their denominators (a_i = c_i q integers) and w = e^{i t / q}.  A primitive with t in its
angle is diag-like with entries e^{i c_i t [L]} = w^{a_i [L]} ([L] in {0, 1}); a global phase e^{i c_i t} = w^{a_i}.
So every entry of U_OUT(t) is a Laurent polynomial in w whose exponents lie in an interval of width
W_OUT = sum_i |a_i| (sum over the occurrences in OUT); the entries of U_REF(t)^dagger likewise (conj(w) = 1/w on the
unit circle), width W_REF.  M(t) = U_OUT U_REF^dagger has entries of width <= W = W_OUT + W_REF, and
M(t) = m(t) I  <=>  M_jk = 0 (j != k) and M_jj - M_00 = 0: Laurent polynomials of width <= W, each w^s r(w) with
deg r <= W, so a non-zero one has at most W roots.  If the instance M(t_j) = m_j I is PROVED at W + 1 values t_j with
pairwise distinct w_j = e^{i t_j / q}, then M(t) = m(t) I for all t.  We take t_j = 2 pi q j / N, j = 0..W, N the
smallest power of two > W: then w_j = e^{2 pi i j / N} are distinct and every instance angle c_i t_j = 2 pi a_i j / N
is a dyadic multiple of pi (the dyadic part of the path sum, where Elim/HH/omega are strongest).
phase='exact': m(t) - 1 is a Laurent polynomial of width <= W too, so W + 1 instance proofs with phase 'exact' prove
m == 1.  Several parameters: product grid (W_k + 1 points per parameter; coefficient by coefficient argument).
Other atoms (exact radians, opaque expressions of OTHER parameters) stay symbolic in the instance proofs, which hold
for every value of them, so the lemma applies for each of their values.  An opaque atom ('o:...') blocks
interpolation (it may depend on the parameter non-linearly): UNKNOWN.
Each instance is proved by qoptct.rot.sympath.prove (aligned, miters; no nested interpolation).
Fewer points than W_k + 1 are refused (UNKNOWN) - the lemma would not apply.
"""
import itertools
import time
from fractions import Fraction
from math import lcm

from .angle import Ang

__all__ = ['degree_bounds', 'instantiate', 'prove_interp']


def _occurrences(prims):
    for p in prims:
        if p[0] == 'ph':
            yield p[2]
        elif p[0] == 'gph':
            yield p[1]


def degree_bounds(out_prims, ref_prims):
    """-> {atom: (q, W)} for every parameter atom 'p:...' (W = width bound of the Laurent polynomials, see lemma)."""
    occ = {}
    for prims in (out_prims, ref_prims):
        for A in _occurrences(prims):
            for k, v in A.c.items():
                if k.startswith('p:'):
                    occ.setdefault(k, []).append(Fraction(v))
    out = {}
    for k, cs in occ.items():
        q = 1
        for c in cs:
            q = lcm(q, c.denominator)
        out[k] = (q, sum(abs(int(c * q)) for c in cs))
    return out


def instantiate(prims, values):
    """Replace each atom in `values` (atom -> Fraction r meaning the value r*pi) by its value."""
    res = []
    for p in prims:
        if p[0] in ('ph', 'gph'):
            A = p[-1]
            if any(k in values for k in A.c):
                d = {k: v for k, v in A.c.items() if k not in values}
                pi = d.get('pi', Fraction(0))
                for k, v in A.c.items():
                    if k in values:
                        pi += v * values[k]
                d['pi'] = pi
                A = Ang(d)
            res.append(p[:-1] + (A,))
        else:
            res.append(p)
    return res


def prove_interp(n, out_prims, ref_prims, budget_sec=60.0, phase='global', max_params=3, max_points=256,
                 points=None):
    """-> dict(verdict=PROVED|UNKNOWN, method='interp', points, ...).  `points` ({atom: count}) is only for tests:
    a count below W_k + 1 is refused."""
    from .sympath import prove
    t0 = time.time()
    res = dict(method='interp')
    atoms = set()
    for prims in (out_prims, ref_prims):
        for A in _occurrences(prims):
            atoms |= set(A.c)
    if any(a.startswith('o:') for a in atoms):
        res.update(verdict='UNKNOWN', why='opaque angle expression present')
        return res
    bounds = degree_bounds(out_prims, ref_prims)
    if not bounds:
        res.update(verdict='UNKNOWN', why='no parameter')
        return res
    if len(bounds) > max_params:
        res.update(verdict='UNKNOWN', why='%d parameters > %d' % (len(bounds), max_params))
        return res
    need = {k: W + 1 for k, (q, W) in bounds.items()}
    cnt = dict(need) if points is None else dict(points)
    short = {k: (cnt.get(k, 0), need[k]) for k in need if cnt.get(k, 0) < need[k]}
    res['points_needed'] = need
    if short:
        res.update(verdict='UNKNOWN', why='too few points (given, needed): %r' % (short,))
        return res
    total = 1
    for k in need:
        total *= cnt[k]
    if total > max_points:
        res.update(verdict='UNKNOWN', why='grid of %d points > %d' % (total, max_points))
        return res
    keys = sorted(need)
    grids = []
    for k in keys:
        q, W = bounds[k]
        N = 1
        while N < cnt[k]:
            N *= 2
        grids.append([Fraction(2 * q * j, N) for j in range(cnt[k])])
    for vals in itertools.product(*grids):
        left = budget_sec - (time.time() - t0)
        if left <= 0:
            res.update(verdict='UNKNOWN', why='time budget exceeded')
            return res
        v = dict(zip(keys, vals))
        r = prove(n, instantiate(out_prims, v), instantiate(ref_prims, v), left, phase=phase, interp=False)
        if r['verdict'] != 'PROVED':
            res.update(verdict='UNKNOWN', why='instance %r not proved: %s' % (
                {k: str(x) + '*pi' for k, x in v.items()}, r.get('why') or r.get('tried')))
            return res
    # the global phase may depend on the parameters: it is claimed to be 0 only when proved with phase='exact'
    res.update(verdict='PROVED', points=total, time=round(time.time() - t0, 3), global_phase_zero=(phase == 'exact'),
               global_phase='0' if phase == 'exact' else 'a function of the parameters (not computed)')
    return res
