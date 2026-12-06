# SPDX-License-Identifier: Apache-2.0
"""Phase folding (rotation merging) with exact symbolic angles (prototype).

Every wire carries an affine F2 function of 'variables': the inputs and one fresh variable per H (as in a path sum;
Amy, arXiv:1805.06908; phase folding as in Feynman and in Nam et al., arXiv:1710.07345, 'rotation merging').
A phase exp(i A [L]) depends only on the value of L in the path term, so all phases with the same L can be moved to the
first place where some wire holds L and added there.  [L xor 1] = 1 - [L] turns a phase on the complement into a
global phase and the negated angle.  Merged angles that are 0 mod 2 pi disappear.
The result is NOT trusted: callers prove it with qoptct.rot.sympath.prove_equal_sym.
"""
from .angle import Ang

__all__ = ['fold']


def fold(n, prims):
    val = [(1 << q, 0) for q in range(n)]      # (mask over variables, constant bit)
    nxt = n
    anchors = {}        # mask -> [index in out, wires tuple, constant bit at the anchor, total angle on [mask]]
    out = []
    gph = Ang()
    for p in prims:
        t = p[0]
        if t == 'h':
            val[p[1]] = (1 << nxt, 0)
            nxt += 1
            out.append(p)
        elif t == 'x':
            m, c = val[p[1]]
            val[p[1]] = (m, c ^ 1)
            out.append(p)
        elif t == 'cx':
            mc, cc = val[p[1]]
            mt, ct = val[p[2]]
            val[p[2]] = (mt ^ mc, ct ^ cc)
            out.append(p)
        elif t == 'swap':
            val[p[1]], val[p[2]] = val[p[2]], val[p[1]]
            out.append(p)
        elif t == 'gph':
            gph = gph + p[1]
        elif t == 'ph':
            m, c = 0, 0
            for q in p[1]:
                m ^= val[q][0]
                c ^= val[q][1]
            A = p[2]
            if c:                       # A [L xor 1] = A - A [L]
                gph = gph + A
                A = -A
            if not m:                   # [0] = 0
                continue
            if m in anchors:
                anchors[m][3] = anchors[m][3] + A
            else:
                wires, wc = p[1], c
                if len(wires) > 1:      # R4: a wire that already holds the parity takes the phase: no CX ladder
                    for q in range(n):
                        if val[q][0] == m:
                            wires, wc = (q,), val[q][1]
                            break
                anchors[m] = [len(out), wires, wc, A]
                out.append(None)        # placeholder
        else:
            raise ValueError(t)
    # fill placeholders
    by_index = {a[0]: a for a in anchors.values()}
    res = []
    for i, p in enumerate(out):
        if p is not None:
            res.append(p)
            continue
        _, wires, c, T = by_index[i]
        T = T.mod(2)
        if T.is_zero_phase():
            continue
        if c:                           # the wire holds L xor 1: (-T) [L xor 1] = -T + T [L]; add T globally
            res.append(('ph', wires, -T))
            gph = gph + T
        else:
            res.append(('ph', wires, T))
    if gph.c:
        res.append(('gph', gph))
    return res
