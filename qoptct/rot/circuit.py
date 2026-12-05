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
    if name == 'cz':
        ph((a,), PI(Fraction(1, 2))); ph((b,), PI(Fraction(1, 2))); ph((a, b), PI(Fraction(-1, 2)))
        return out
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
    prims = []
    for ins in qc.data:
        op = ins.operation
        if ins.clbits or op.name in ('measure', 'reset') or getattr(op, 'condition', None):
            raise Unsupported('non-unitary instruction: %s' % op.name)
        qs = tuple(qc.find_bit(q).index for q in ins.qubits)
        angs = [from_qiskit_param(p, snap, rec) for p in op.params]
        prims += expand(op.name, qs, angs)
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
