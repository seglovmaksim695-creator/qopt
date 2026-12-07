# SPDX-License-Identifier: Apache-2.0
"""Primitive form of circuits with exact (possibly symbolic) angles, for qoptct.rot (prototype).

Primitives (time order):
    ('h', q)  ('x', q)  ('cx', c, t)  ('swap', a, b)
    ('ph', qs, A)   phase exp(i * A * [W_q1 xor ... xor W_qk])   (A an exact Ang; qs a tuple of wires)
    ('gph', A)      global phase exp(i * A)
The identities used by `expand` (all exact, Qiskit conventions):
    z,s,sdg,t,tdg,p,u1,phase : ph(q, pi, pi/2, -pi/2, pi/4, -pi/4, l)
    rz(t)    = ph(q, t) . gph(-t/2)
    rx(t)    = h . rz(t) . h                 ry(t) = sdg . h . rz(t) . h . s      (time order, left first)
    sx       = h . s . h                      sxdg  = h . sdg . h
    y        = z . x . gph(pi/2)              u(t,f,l) = rz(l) . ry(t) . rz(f) . gph((f+l)/2)
    cz       = ph(a, pi/2) ph(b, pi/2) ph(a^b, -pi/2)
    cp(l)    = ph(a, l/2) ph(b, l/2) ph(a^b, -l/2)
    crz(t)   = ph(t, t/2) ph(c^t, -t/2)
    rzz(t)   = ph(a^b, t) . gph(-t/2)
The inverse of a primitive list is the reversed list with every angle negated.
"""
from fractions import Fraction

from .angle import Ang, from_qiskit_param

__all__ = ['expand', 'inverse', 'from_qiskit', 'to_qiskit', 'Unsupported']

PI = Ang.pi


class Unsupported(ValueError):
    pass


def expand(name, qs, angs):
    out = []

    def ph(qq, a):
        out.append(('ph', tuple(qq), a))

    def rz(q, a):
        ph((q,), a)
        out.append(('gph', a.scale(Fraction(-1, 2))))
    fixed = {'z': 1, 's': Fraction(1, 2), 'sdg': Fraction(-1, 2), 't': Fraction(1, 4), 'tdg': Fraction(-1, 4)}
    if name in ('id', 'barrier', 'delay'):
        return out
    if name == 'h':
        return [('h', qs[0])]
    if name == 'x':
        return [('x', qs[0])]
    if name in ('cx', 'cnot'):
        return [('cx', qs[0], qs[1])]
    if name == 'swap':
        return [('swap', qs[0], qs[1])]
    if name in fixed:
        ph(qs, PI(fixed[name]))
        return out
    if name in ('p', 'u1', 'phase'):
        ph(qs, angs[0])
        return out
    if name == 'rz':
        rz(qs[0], angs[0])
        return out
    if name == 'rx':
        out.append(('h', qs[0])); rz(qs[0], angs[0]); out.append(('h', qs[0]))
        return out
    if name == 'ry':
        ph(qs, PI(Fraction(-1, 2))); out.append(('h', qs[0])); rz(qs[0], angs[0]); out.append(('h', qs[0]))
        ph(qs, PI(Fraction(1, 2)))
        return out
    if name == 'sx':
        return [('h', qs[0]), ('ph', (qs[0],), PI(Fraction(1, 2))), ('h', qs[0])]
    if name == 'sxdg':
        return [('h', qs[0]), ('ph', (qs[0],), PI(Fraction(-1, 2))), ('h', qs[0])]
    if name == 'y':
        return [('ph', (qs[0],), PI(1)), ('x', qs[0]), ('gph', PI(Fraction(1, 2)))]
    if name in ('u', 'u3'):
        t, f, l = angs
        out += expand('rz', qs, [l]) + expand('ry', qs, [t]) + expand('rz', qs, [f])
        out.append(('gph', (f + l).scale(Fraction(1, 2))))
        return out
    a, b = (qs + (None, None))[:2]
    h2 = Fraction(1, 2)
    if name == 'u2':
        return expand('u', qs, [PI(h2), angs[0], angs[1]])
    if name == 'r':                     # r(theta, phi) = u(theta, phi - pi/2, pi/2 - phi)
        return expand('u', qs, [angs[0], angs[1] - PI(h2), PI(h2) - angs[1]])
    if name == 'cy':
        return expand('sdg', (b,), []) + [('cx', a, b)] + expand('s', (b,), [])
    if name == 'ch':
        return expand('ry', (b,), [PI(Fraction(-1, 4))]) + expand('cz', qs, []) + expand('ry', (b,), [PI(Fraction(1, 4))])
    if name == 'cs':
        return expand('cp', qs, [PI(h2)])
    if name == 'csdg':
        return expand('cp', qs, [PI(-h2)])
    if name == 'csx':
        return [('h', b)] + expand('cp', qs, [PI(h2)]) + [('h', b)]
    if name == 'crx':
        return [('h', b)] + expand('crz', qs, [angs[0]]) + [('h', b)]
    if name == 'cry':
        return (expand('ry', (b,), [angs[0].scale(h2)]) + [('cx', a, b)] + expand('ry', (b,), [-angs[0].scale(h2)])
                + [('cx', a, b)])
    if name in ('ccz', 'ccx', 'toffoli'):
        # R4: the standard 6-CX form (Qiskit's definition of ccx without its two H on the target): the phase-ladder form
        # of the same operator costs 10 CX.  M below is exactly CCZ, ccx = H(c) M H(c).
        a_, b_, c = qs
        t_, td_ = PI(Fraction(1, 4)), PI(Fraction(-1, 4))
        m = [('cx', b_, c), ('ph', (c,), td_), ('cx', a_, c), ('ph', (c,), t_), ('cx', b_, c), ('ph', (c,), td_),
             ('cx', a_, c), ('ph', (b_,), t_), ('ph', (c,), t_), ('cx', a_, b_), ('ph', (a_,), t_), ('ph', (b_,), td_),
             ('cx', a_, b_)]
        return m if name == 'ccz' else [('h', c)] + m + [('h', c)]
    if name in ('cswap', 'fredkin'):
        return [('cx', qs[2], qs[1])] + expand('ccx', qs, []) + [('cx', qs[2], qs[1])]
    if name == 'rxx':
        return [('h', a), ('h', b)] + expand('rzz', qs, angs) + [('h', a), ('h', b)]
    if name == 'ryy':
        m = PI(-h2)
        return (expand('rx', (a,), [PI(h2)]) + expand('rx', (b,), [PI(h2)]) + expand('rzz', qs, angs)
                + expand('rx', (a,), [m]) + expand('rx', (b,), [m]))
    if name == 'dcx':
        return [('cx', a, b), ('cx', b, a)]
    if name == 'iswap':
        return (expand('s', (a,), []) + expand('s', (b,), []) + [('h', a), ('cx', a, b), ('cx', b, a), ('h', b)])
    if name in ('cu', 'cu3'):
        th, f, l = angs[:3]
        g = angs[3] if name == 'cu' else Ang()
        out = []
        if g.c:
            out += expand('p', (a,), [g])
        out += expand('p', (a,), [(l + f).scale(h2)]) + expand('p', (b,), [(l - f).scale(h2)])
        out += [('cx', a, b)] + expand('u', (b,), [-th.scale(h2), Ang(), -(f + l).scale(h2)]) + [('cx', a, b)]
        out += expand('u', (b,), [th.scale(h2), f, Ang()])
        return out
    if name == 'cz':
        return [('h', b), ('cx', a, b), ('h', b)]          # R4: 1 CX (the phase-ladder form costs 2)
    if name in ('cp', 'cu1', 'cphase'):
        h = angs[0].scale(Fraction(1, 2))
        ph((a,), h); ph((b,), h); ph((a, b), -h)
        return out
    if name == 'crz':
        h = angs[0].scale(Fraction(1, 2))
        ph((b,), h); ph((a, b), -h)
        return out
    if name == 'rzz':
        ph((a, b), angs[0]); out.append(('gph', angs[0].scale(Fraction(-1, 2))))
        return out
    raise Unsupported('gate not supported by qoptct.rot: %s' % name)


def inverse(prims):
    out = []
    for p in reversed(prims):
        if p[0] == 'ph':
            out.append(('ph', p[1], -p[2]))
        elif p[0] == 'gph':
            out.append(('gph', -p[1]))
        else:
            out.append(p)
    return out


def from_qiskit(qc, snap=True, rec=None):
    """QuantumCircuit -> (n, prims).  Measurements, resets, classical control: Unsupported."""
    from .qasm import _special_kind, expand_custom, std_name
    prims = []
    qc = expand_custom(qc)           # a user gate is read through its definition; the NAME proves nothing
    for ins in qc.data:
        op = ins.operation
        kind = _special_kind(op)
        if ins.clbits or kind in ('measure', 'reset') or getattr(op, 'condition', None):
            raise Unsupported('non-unitary instruction: %s' % op.name)
        qs = tuple(qc.find_bit(q).index for q in ins.qubits)
        if kind == 'barrier':
            continue
        if kind == 'global_phase':
            prims.append(('gph', from_qiskit_param(op.params[0], snap, rec)))
            continue
        nm = std_name(op)
        if nm is None:
            raise Unsupported('instruction is not a library gate: %s' % op.name)
        angs = [from_qiskit_param(p, snap, rec) for p in op.params]
        prims += expand(nm, qs, angs)
    gp = qc.global_phase
    if gp:
        prims.append(('gph', from_qiskit_param(gp, snap, rec)))
    return qc.num_qubits, prims


def to_qiskit(n, prims, env=None, symbols=None):
    """Primitive list -> QuantumCircuit.  Angles are rendered as floats (env binds symbol atoms) or, with
    symbols={atom: Parameter}, as parameter expressions.  ph on several wires is written with CX ladders."""
    import math
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(n)
    gp = 0.0

    def val(a):
        if symbols is None:
            return a.value(env)
        s = 0
        for k, v in a.c.items():
            if k == 'pi':
                s = s + float(v) * math.pi
            elif k == 'rad':
                s = s + float(v)
            else:
                s = s + float(v) * symbols[k]
        return s
    for p in prims:
        if p[0] == 'h':
            qc.h(p[1])
        elif p[0] == 'x':
            qc.x(p[1])
        elif p[0] == 'cx':
            qc.cx(p[1], p[2])
        elif p[0] == 'swap':
            qc.swap(p[1], p[2])
        elif p[0] == 'gph':
            gp = gp + val(p[1])
        else:
            qs, a = p[1], p[2]
            t = qs[-1]
            for c in qs[:-1]:
                qc.cx(c, t)
            qc.p(val(a), t)
            for c in reversed(qs[:-1]):
                qc.cx(c, t)
    qc.global_phase = gp
    return qc
