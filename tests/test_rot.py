"""Tests of the qoptct.rot prototype: exact angles, symbolic path sum, phase folding, canaries."""
import math
import random

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.quantum_info import Operator

from qoptct.rot.angle import Ang, from_qiskit_param
from qoptct.rot.circuit import from_qiskit, to_qiskit, expand
from qoptct.rot.fold import fold
from qoptct.rot.sympath import prove_equal_sym, prove_aligned, prove


def _env(prims, rng):
    atoms = set()
    for p in prims:
        if p[0] in ('ph', 'gph'):
            atoms |= {a for a in p[-1].atoms() if a.startswith(('p:', 'o:'))}
    return {a: rng.uniform(-3, 3) for a in atoms}


def _num_equal(n, a, b, env):
    ua = Operator(to_qiskit(n, a, env)).data
    ub = Operator(to_qiskit(n, b, env)).data
    k = np.unravel_index(np.argmax(abs(ub)), ub.shape)
    ph = ua[k] / ub[k]
    return np.max(abs(ua - ph * ub)) < 1e-9 and abs(abs(ph) - 1) < 1e-9


def test_expand_matches_qiskit():
    rng = random.Random(1)
    for name, k, nq in [('rz', 1, 1), ('rx', 1, 1), ('ry', 1, 1), ('p', 1, 1), ('u', 3, 1), ('sx', 0, 1),
                        ('sxdg', 0, 1), ('y', 0, 1), ('cz', 0, 2), ('cp', 1, 2), ('crz', 1, 2), ('rzz', 1, 2),
                        ('s', 0, 1), ('t', 0, 1), ('tdg', 0, 1), ('sdg', 0, 1), ('z', 0, 1), ('h', 0, 1)]:
        vals = [rng.uniform(-4, 4) for _ in range(k)]
        qc = QuantumCircuit(nq)
        getattr(qc, name)(*vals, *range(nq))
        n, prims = from_qiskit(qc, snap=False)
        # exact operator including the global phase
        assert np.allclose(Operator(to_qiskit(n, prims)).data, Operator(qc).data, atol=1e-10), name


def test_fold_and_prove_numeric_and_symbolic():
    a, b = Parameter('a'), Parameter('b')
    qc = QuantumCircuit(3)
    qc.cx(0, 1); qc.rz(a, 1); qc.cx(0, 1); qc.h(2); qc.cx(1, 0); qc.cx(1, 0)
    qc.cx(0, 1); qc.rz(b, 1); qc.cx(0, 1); qc.rz(0.3, 0); qc.x(0); qc.rz(0.2, 0); qc.h(2)
    qc.t(1); qc.rzz(2 * a, 0, 1); qc.cx(1, 0); qc.rz(-a - b, 0); qc.cx(1, 0)
    n, prims = from_qiskit(qc)
    out = fold(n, prims)
    nph = lambda P: sum(1 for p in P if p[0] == 'ph')
    assert nph(out) < nph(prims)
    r = prove_equal_sym(n, out, prims)
    assert r['verdict'] == 'PROVED', r
    assert prove_aligned(n, out, prims)['verdict'] == 'PROVED'
    rng = random.Random(2)
    for _ in range(3):
        assert _num_equal(n, out, prims, _env(prims, rng))


def _canaries(prims, rng):
    """Damaged variants that must never be PROVED."""
    idx = [i for i, p in enumerate(prims) if p[0] == 'ph']
    cx = [i for i, p in enumerate(prims) if p[0] == 'cx']
    out = []
    if idx:
        i = rng.choice(idx)
        c = list(prims); p = c[i]; c[i] = ('ph', p[1], p[2] + Ang({'rad': 1e-3})); out.append(('angle+1e-3', c))
        c = list(prims); p = c[i]; c[i] = ('ph', p[1], -p[2]); out.append(('sign', c))
        nq = 1 + max(max(q for q in pp[1:] if isinstance(q, int)) if pp[0] != 'ph' else max(pp[1])
                     for pp in prims if pp[0] != 'gph')
        c = list(prims); p = c[i]
        other = [q for q in range(nq) if q not in p[1]]
        if other:
            c[i] = ('ph', (rng.choice(other),), p[2]); out.append(('moved', c))
        syms = sorted({a for pp in prims if pp[0] == 'ph' for a in pp[2].atoms() if a.startswith('p:')})
        if len(syms) >= 2:
            s1, s2 = syms[0], syms[1]
            j = next((j for j in idx if s1 in prims[j][2].atoms()), None)
            if j is not None:
                A = prims[j][2]
                B = Ang({(s2 if k == s1 else s1 if k == s2 else k): v for k, v in A.c.items()})
                if B != A:
                    c = list(prims); c[j] = ('ph', prims[j][1], B); out.append(('swap-param', c))
    if cx:
        i = rng.choice(cx); c = list(prims); del c[i]; out.append(('drop-cx', c))
    return out


def test_canaries_never_proved():
    a, b = Parameter('a'), Parameter('b')
    qc = QuantumCircuit(3)
    qc.h(0); qc.cx(0, 1); qc.rz(a, 1); qc.cx(1, 2); qc.rz(b, 2); qc.rx(0.7, 0); qc.cx(0, 2); qc.rz(a + b, 2)
    qc.cp(0.4, 0, 1); qc.h(1); qc.rz(0.1, 1)
    n, prims = from_qiskit(qc)
    out = fold(n, prims)
    assert prove_equal_sym(n, out, prims)['verdict'] == 'PROVED'
    rng = random.Random(5)
    assert prove_aligned(n, out, prims)['verdict'] == 'PROVED'
    cans = _canaries(out, rng)
    assert len(cans) == 5
    for name, bad in cans:
        for r in (prove_equal_sym(n, bad, prims), prove_aligned(n, bad, prims), prove(n, bad, prims)):
            assert r['verdict'] != 'PROVED', name
        assert not _num_equal(n, bad, prims, _env(prims, rng)), name   # the canary really is wrong


def test_aligned_needs_same_phase_function():
    # CZ written two ways: same function, different phase-polynomial coefficients -> aligned must still agree
    qc1 = QuantumCircuit(2); qc1.cz(0, 1)
    qc2 = QuantumCircuit(2); qc2.h(1); qc2.cx(0, 1); qc2.h(1)
    n, p1 = from_qiskit(qc1); _, p2 = from_qiskit(qc2)
    assert prove(n, p2, p1)['verdict'] == 'PROVED'
    # a symbolic phase on x0 vs on x1: never PROVED
    a = Parameter('a')
    q1 = QuantumCircuit(2); q1.rz(a, 0)
    q2 = QuantumCircuit(2); q2.rz(a, 1)
    _, r1 = from_qiskit(q1); _, r2 = from_qiskit(q2)
    assert prove(2, r2, r1)['verdict'] != 'PROVED'
    # complement: rz(a) after X equals X; rz(-a) up to global phase
    q3 = QuantumCircuit(1); q3.x(0); q3.rz(a, 0)
    q4 = QuantumCircuit(1); q4.rz(-a, 0); q4.x(0)
    _, r3 = from_qiskit(q3); _, r4 = from_qiskit(q4)
    assert prove_aligned(1, r4, r3)['verdict'] == 'PROVED'


def test_param_reading():
    a = Parameter('a')
    assert from_qiskit_param(2 * a + math.pi / 4) == Ang({'p:a': 2, 'pi': ang_frac(1, 4)})
    A = from_qiskit_param(a * a)
    assert len(A.c) == 1 and list(A.c)[0].startswith('o:')
    assert from_qiskit_param(0.1, snap=True) == Ang({'rad': 0.1})


def ang_frac(p, q):
    from fractions import Fraction
    return Fraction(p, q)
