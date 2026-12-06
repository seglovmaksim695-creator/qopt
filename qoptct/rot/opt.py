# SPDX-License-Identifier: Apache-2.0
"""Rotation optimizer on the primitive form (qoptct.rot.circuit): fold -> cancel inverse neighbours -> CX pass on
phase-polynomial blocks -> fold.  Nothing here is trusted: `qoptct rot optimize` proves the WRITTEN result against the
input (qoptct.rot.cli.fold_text with xform=optimize_prims) and writes the input back otherwise.

Pieces
    cancel(prims)        h h, x x, cx cx, swap swap cancel when nothing else touches their wires in between (a
                         single-wire phase on the control side of a CX is skipped: it commutes with the CX)
    cx_pass(n, prims)    maximal blocks of cx / swap / phases (no h, no x) are phase polynomials  sum_L A_L [L]  plus a
                         linear map; GraySynth (Amy-Azimzadeh-Mosca, qoptct.contrib.cxpass.gray) re-synthesises the block
                         and the block is replaced only if it has strictly fewer CX (a swap counts 3, a phase on k wires
                         counts 2(k-1)).  Angles are never inspected, so symbolic angles are fine.
    name_gates(gates)    written phase gates: 0 mod 2pi dropped, pi -> z, +-pi/2 -> s/sdg, +-pi/4 -> t/tdg
"""
import random
import time

from .angle import Ang
from .fold import fold

__all__ = ['optimize_prims', 'cancel', 'cx_pass', 'name_gates', 'cx_cost']


def cx_cost(prims):
    c = 0
    for p in prims:
        if p[0] == 'cx':
            c += 1
        elif p[0] == 'swap':
            c += 3
        elif p[0] == 'ph':
            c += 2 * (len(p[1]) - 1)
    return c


def cancel(prims):
    """Cancel neighbouring self-inverse gates (repeated until nothing changes)."""
    cur = list(prims)
    while True:
        out = []
        stack = {}            # wire -> list of indices into out of live gates touching the wire
        for p in cur:
            t = p[0]
            if t == 'gph':
                out.append(p)
                continue
            if t in ('h', 'x'):
                ws = (p[1],)
            elif t in ('cx', 'swap'):
                ws = (p[1], p[2])
            else:
                ws = tuple(p[1])
            hit = None
            if t in ('h', 'x', 'cx', 'swap'):
                tops = []
                for k, w in enumerate(ws):
                    st = stack.get(w, [])
                    j = len(st) - 1
                    if t == 'cx' and k == 0:      # control wire: skip single-wire phases
                        while j >= 0 and out[st[j]][0] == 'ph' and len(out[st[j]][1]) == 1:
                            j -= 1
                    tops.append(st[j] if j >= 0 else None)
                i = tops[0]
                if i is not None and all(x == i for x in tops):
                    q = out[i]
                    if q[0] == t and (q[1:] == p[1:] or (t == 'swap' and q[1:] == (p[2], p[1]))):
                        hit = i
            if hit is not None:
                out[hit] = None
                for w in ws:
                    st = stack[w]
                    st.remove(hit)
                continue
            out.append(p)
            for w in ws:
                stack.setdefault(w, []).append(len(out) - 1)
        res = [p for p in out if p is not None]
        if len(res) == len(cur):
            return res
        cur = res


def _block_terms(n, block):
    rows = [1 << q for q in range(n)]
    terms = {}
    order = []
    cost0 = 0
    for p in block:
        t = p[0]
        if t == 'cx':
            rows[p[2]] ^= rows[p[1]]
            cost0 += 1
        elif t == 'swap':
            rows[p[1]], rows[p[2]] = rows[p[2]], rows[p[1]]
            cost0 += 3
        elif t == 'ph':
            m = 0
            for q in p[1]:
                m ^= rows[q]
            cost0 += 2 * (len(p[1]) - 1)
            if not m:
                continue
            if m in terms:
                terms[m] = terms[m] + p[2]
            else:
                terms[m] = p[2]
                order.append(m)
    return rows, terms, order, cost0


def _synth(n, rows, terms, order, cost0, rng, tries):
    from ..contrib.cxpass import gray
    best = None
    for mode in ('max', 'bal'):
        for _ in range(tries):
            try:
                ops = gray.gray_path(n, order, rows, rng, mode=mode, tailtries=2)
            except (RuntimeError, ValueError):
                continue
            if len(ops) >= cost0 or (best is not None and len(ops) >= len(best[0])):
                continue
            S = [1 << i for i in range(n)]
            pend = set(order)
            seq = []
            for w in range(n):
                if S[w] in pend:
                    pend.discard(S[w])
                    seq.append(('ph', (w,), terms[S[w]]))
            for c, t in ops:
                S[t] ^= S[c]
                seq.append(('cx', c, t))
                if S[t] in pend:
                    pend.discard(S[t])
                    seq.append(('ph', (t,), terms[S[t]]))
            if pend or S != list(rows):
                continue
            best = (ops, seq)
    return best


def cx_pass(n, prims, seed=0, tries=6, work=5e7, budget=300.0, min_gain=1):
    """-> (new prims, info).  `work` is a deterministic budget (about terms*wires*tries per block; the result does not
    depend on the machine speed); `budget` is only an emergency wall-clock cap in seconds."""
    rng = random.Random(seed)
    end = time.time() + budget
    left = [work]
    out, block = [], []
    info = dict(blocks=0, improved=0)

    def flush():
        nonlocal block
        if not block:
            return
        b, block = block, []
        if sum(p[0] in ('cx', 'swap') for p in b) < 2 or time.time() > end:
            out.extend(b)
            return
        info['blocks'] += 1
        rows, terms, order, cost0 = _block_terms(n, b)
        if cost0 < 2 or len(order) > 4000:
            out.extend(b)
            return
        need = (len(order) + cost0) * n * tries * 2
        if need > left[0]:
            info['skipped_work'] = info.get('skipped_work', 0) + 1
            out.extend(b)
            return
        left[0] -= need
        r = _synth(n, rows, terms, order, cost0, rng, tries)
        if r is not None and len(r[0]) <= cost0 - min_gain:
            out.extend(r[1])
            gp = [p for p in b if p[0] == 'gph']
            out.extend(gp)
            info['improved'] += 1
        else:
            out.extend(b)
    for p in prims:
        if p[0] in ('cx', 'swap', 'ph', 'gph'):
            block.append(p)
        else:
            flush()
            out.append(p)
    flush()
    return out, info


def optimize_prims(n, prims, cx=True, work=5e7):
    """fold -> cancel -> CX pass -> cancel -> fold.  Never returns a result with more CX than `fold` alone."""
    base = fold(n, prims)
    cur = cancel(base)
    if cx:
        new, _ = cx_pass(n, cur, work=work)
        new = fold(n, cancel(new))
        if cx_cost(new) <= cx_cost(cur):
            cur = new
    cur = fold(n, cur)
    return cur if cx_cost(cur) <= cx_cost(base) else base


def name_gates(gates):
    """Rewrite single-qubit phase gates p/u1 with an angle that is a multiple of pi/4 into named gates; drop 0 mod 2pi."""
    from fractions import Fraction
    named = {Fraction(1): 'z', Fraction(1, 2): 's', Fraction(3, 2): 'sdg', Fraction(1, 4): 't', Fraction(7, 4): 'tdg'}
    out = []
    for g in gates:
        name, qs, angs = g
        if name in ('p', 'u1') and len(angs) == 1 and angs[0].only_pi():
            k = angs[0].pi_coef() % 2
            if k == 0:
                continue
            if k in named:
                out.append((named[k], qs, ()))
                continue
        out.append(g)
    return out
