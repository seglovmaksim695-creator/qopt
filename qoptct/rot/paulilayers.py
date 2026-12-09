# SPDX-License-Identifier: Apache-2.0
"""Depth-aware Pauli-rotation synthesis (Q2): commuting layers instead of one long Rustiq network.

    U = e^{ig} C R_m ... R_1      (qoptct.rot.pauliframe normal form, as in paulisynth)

The rotation list is cut into LEVELS: level(i) = 1 + max level of the earlier rotations that do not commute with i, so every
level is a set of mutually commuting rotations and the level order is a linear extension of the commutation trace (the
operator is unchanged).  A level is cut again into subgroups in which every qubit carries ONE Pauli letter, written as
    local basis change - parity phases (prims ('ph', wires, a), written as CX trees) - basis change back.
The parity phases of a subgroup are ordered by an earliest-start list scheduler (a graph edge colouring for ZZ-layers such as
QAOA), so that rotations on disjoint wires run in parallel.  `hybrid` then replaces subgroups by CX-minimal Rustiq syntheses of
the same subgroup while the total depth stays within a cap.

Nothing here is trusted: `qoptct rot pauli` proves the WRITTEN result against the input with the exact Pauli-frame normal form
(PROVED only) and falls back otherwise.
"""
import random

from .circuit import expand
from .paulisynth import SynthFailed, _clifford_circuit, _gates_to_prims, frame_tableau, network

__all__ = ['levels', 'layered', 'hybrid']

_MAX_ROTS = 3000


def _commute(P, Q):
    return ((P[0] & Q[1]).bit_count() + (P[1] & Q[0]).bit_count()) & 1 == 0


def levels(rots):
    """[(P, theta)] in time order -> list of levels (lists of rotations, in original order inside a level)."""
    lev = []
    out = []
    for i, (P, th) in enumerate(rots):
        k = 0
        for j in range(i):
            if lev[j] >= k and not _commute(rots[j][0], P):
                k = lev[j] + 1
        lev.append(k)
        while len(out) <= k:
            out.append([])
        out[k].append((P, th))
    return out


def _letters(P):
    """-> {qubit: 'X'|'Y'|'Z'} of a Hermitian positive Pauli (x, z, e)."""
    x, z = P[0], P[1]
    d = {}
    q = 0
    m = x | z
    while m:
        if m & 1:
            a, b = (x >> q) & 1, (z >> q) & 1
            d[q] = 'Y' if a and b else ('X' if a else 'Z')
        m >>= 1
        q += 1
    return d


def _subgroups(level):
    """Cut a commuting level into subgroups with one Pauli letter per qubit (first fit, order kept)."""
    subs = []
    for P, th in level:
        L = _letters(P)
        for s in subs:
            if all(s[0].get(q, l) == l for q, l in L.items()):
                s[0].update(L)
                s[1].append((tuple(sorted(L)), th))
                break
        else:
            subs.append([dict(L), [(tuple(sorted(L)), th)]])
    return [(b, it) for b, it in subs]


def _cost(w):
    return 2 * (w - 1).bit_length() + 1          # CX tree of depth ceil(log2 w) both ways + the phase


def _order(items, variant):
    """Earliest-start list scheduling of parity phases; -> (ordered items, depth estimate)."""
    m = len(items)
    rem = {}
    for qs, _ in items:
        for q in qs:
            rem[q] = rem.get(q, 0) + 1
    t = {}
    left = list(range(m))
    out = []
    depth = 0
    rnd = random.Random(variant)
    noise = [rnd.random() for _ in range(m)]
    while left:
        best, bk = None, None
        for i in left:
            qs = items[i][0]
            st = max((t.get(q, 0) for q in qs), default=0)
            heavy = sum(rem[q] for q in qs)
            if variant == 0:
                k = (st, -heavy, i)
            elif variant == 1:
                k = (st, -len(qs), -heavy, i)
            elif variant == 2:
                k = (st, i)
            else:
                k = (st, -heavy + noise[i] * 3, i)
            if bk is None or k < bk:
                best, bk = i, k
        qs = items[best][0]
        end = bk[0] + _cost(len(qs))
        for q in qs:
            t[q] = end
            rem[q] -= 1
        depth = max(depth, end)
        left.remove(best)
        out.append(items[best])
    return out, depth


def _emit_sub(basis, items, tries=7):
    """Subgroup -> prims: basis in, parity phases (best of several schedules), basis out."""
    best = None
    for v in range(tries):
        o, d = _order(items, v)
        if best is None or d < best[1]:
            best = (o, d)
    pre, post = [], []
    for q in sorted(basis):
        l = basis[q]
        if l == 'X':
            pre.append(('h', q))
            post.append(('h', q))
        elif l == 'Y':
            pre += expand('sdg', (q,), []) + [('h', q)]
            post += [('h', q)] + expand('s', (q,), [])
    out = list(pre)
    for qs, th in best[0]:
        out.append(('ph', tuple(qs), th.scale(2)))      # exp(-i th Z..Z) = e^{-i th} ph(qs, 2 th)
        out.append(('gph', th.scale(-1)))
    out += post
    return out


def layered(n, prims, split=True):
    """-> (prims of D V, segments) : V = the subgroups in level order, segments = [(start, end)] index ranges of the
    subgroups in the result.  Raises SynthFailed."""
    F, rots = network(n, prims, split)
    if len(rots) > _MAX_ROTS:
        raise SynthFailed('too many rotations for layered synthesis')
    out, segs = [], []
    for lv in levels(rots):
        for basis, items in _subgroups(lv):
            seg = _emit_sub(basis, items)
            segs.append((len(out), len(out) + len(seg)))
            out += seg
    out += _gates_to_prims(_clifford_circuit(frame_tableau(F)))
    return out, segs


def _upgrade(n, base, segs, cap, post, work_ok, span=3):
    """Windows of up to `span` consecutive subgroups are resynthesised by Rustiq (fewest CX, ties by depth; free order when
    all rotations of the window commute); windows are put back greedily (most CX saved per layer added) while the depth of
    the whole stays within max(cap, current depth)."""
    from .depth import prims_depth
    from .opt import cx_cost
    from .paulisynth import best_resynth
    pieces = [base[a:b] for a, b in segs]
    tail = base[segs[-1][1]:] if segs else []

    def whole(ps):
        return sum(ps, []) + tail
    cur_d = prims_depth(n, whole(pieces))

    def kf(n_, p):
        return (cx_cost(p), prims_depth(n_, p))
    cands = []
    for i in range(len(pieces)):
        for j in range(i, min(i + span, len(pieces))):
            win = sum(pieces[i:j + 1], [])
            c0 = cx_cost(win)
            if c0 == 0:
                continue
            if work_ok is not None and not work_ok():
                break
            try:
                alt, _ = best_resynth(n, win, post=post, key=kf)
            except SynthFailed:
                continue
            gain = c0 - cx_cost(alt)
            if gain > 0:
                dd = max(0, prims_depth(n, alt) - prims_depth(n, win))
                cands.append((-gain / (1.0 + dd), i, j, alt))
    cands.sort(key=lambda c: (c[0], c[1], c[2]))
    taken = [False] * len(pieces)
    for _, i, j, alt in cands:
        if any(taken[i:j + 1]):
            continue
        old = pieces[i:j + 1]
        pieces[i:j + 1] = [alt] + [[] for _ in range(j - i)]
        d = prims_depth(n, whole(pieces))
        if d <= max(cap, cur_d):
            cur_d = d
            for k in range(i, j + 1):
                taken[k] = True
        else:
            pieces[i:j + 1] = old
    return whole(pieces)


def hybrid(n, prims, cap, post=None, work_ok=None, upgrade=True):
    """Layered synthesis (both normal-form variants), then CX-saving Rustiq replacement of subgroups while the depth of the
    whole stays <= cap (None: the depth of the layered result).  -> prims, the best by (depth > cap, CX, depth).  Raises SynthFailed when no variant worked."""
    from .depth import prims_depth
    from .opt import cx_cost
    best = None
    for split in (True, False):
        try:
            base, segs = layered(n, prims, split)
        except SynthFailed:
            continue
        lim = cap if cap is not None else prims_depth(n, post(n, base) if post else base)    # None: add no depth
        cur = _upgrade(n, base, segs, lim, post, work_ok) if (upgrade and segs) else base
        if post is not None:
            cur = post(n, cur)
        d = prims_depth(n, cur)
        k = (d > lim, cx_cost(cur), d) if cap is not None else (d, cx_cost(cur))
        if best is None or k < best[0]:
            best = (k, cur)
    if best is None:
        raise SynthFailed('layered synthesis failed')
    return best[1]
