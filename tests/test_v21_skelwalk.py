# SPDX-License-Identifier: Apache-2.0
"""V21 skeleton walk: exact expansions, upper bound >= true distance, lower bound <= true distance, check integration."""
import math
import random
from fractions import Fraction

import numpy as np
import pytest

qiskit = pytest.importorskip('qiskit')
from qiskit import QuantumCircuit, qasm2, transpile  # noqa: E402
from qiskit.quantum_info import Operator  # noqa: E402

from qoptct.rot import blockcert as bc  # noqa: E402
from qoptct.rot.skelwalk import (WalkFail, _expand, product_lower_bound, walk, walk_texts)  # noqa: E402


TOL = 5e-15          # accuracy of the numerical truth (eigenvalues of <= 32x32 unitaries)


def dist(a, b):
    """min_phi ||A - e^{i phi} B||_op, numerically (operators of <= 8 qubits)"""
    A, B = Operator(a).data, Operator(b).data
    M = B.conj().T @ A
    ph = np.sort(np.angle(np.linalg.eigvals(M)) % (2 * math.pi))
    gaps = np.diff(np.concatenate([ph, [ph[0] + 2 * math.pi]]))
    w = 2 * math.pi - gaps.max()
    return 2 * math.sin(w / 4)


def _rt(qc):
    return qasm2.loads(qasm2.dumps(qc), include_path=qasm2.LEGACY_INCLUDE_PATH,
                       custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)


def gl(qc):
    return bc.gate_list(qc)


def _apply_list(n, glist):
    from qiskit.circuit.library import (CXGate, CZGate, HGate, PhaseGate, RYGate, RZGate, SdgGate, SGate, SXGate,
                                        TdgGate, TGate, U1Gate, U3Gate, XGate)
    T = {'cx': CXGate, 'cz': CZGate, 'h': HGate, 'p': PhaseGate, 'ry': RYGate, 'rz': RZGate, 's': SGate, 'sdg': SdgGate,
         't': TGate, 'tdg': TdgGate, 'sx': SXGate, 'x': XGate, 'u1': U1Gate, 'u3': U3Gate}
    qc = QuantumCircuit(n)
    for name, ws, prm in glist:
        qc.append(T[name](*[float(x) for x in prm]), list(ws))
    return qc


@pytest.mark.parametrize('name,nq,npar', [('cp', 2, 1), ('cu1', 2, 1), ('crz', 2, 1), ('cry', 2, 1), ('crx', 2, 1),
                                          ('cy', 2, 0), ('ch', 2, 0), ('rzz', 2, 1), ('rxx', 2, 1), ('ccx', 3, 0),
                                          ('ccz', 3, 0), ('cswap', 3, 0)])
def test_expand_is_exact_identity(name, nq, npar):
    rnd = random.Random(7)
    for _ in range(3):
        prm = [rnd.uniform(-4, 4) for _ in range(npar)]
        ws = tuple(rnd.sample(range(nq), nq))
        qc = QuantumCircuit(nq)
        getattr(qc, name if name != 'cu1' else 'cp')(*prm, *ws)
        ex = _expand(name, ws, prm)
        U = Operator(qc).data
        V = Operator(_apply_list(nq, ex)).data
        assert np.allclose(U, V, atol=1e-12)          # equal INCLUDING the global phase


def _rand_circ(n, m, rnd, gates=('h', 'cx', 'rz', 't', 'sx', 'cp', 'ry', 's')):
    qc = QuantumCircuit(n)
    for _ in range(m):
        g = rnd.choice(gates)
        if g in ('cx', 'cp', 'swap'):
            a, b = rnd.sample(range(n), 2)
            if g in ('cx', 'swap'):
                getattr(qc, g)(a, b)
            else:
                qc.cp(rnd.uniform(-3, 3), a, b)
        elif g in ('rz', 'ry'):
            getattr(qc, g)(rnd.uniform(-3, 3), rnd.randrange(n))
        else:
            getattr(qc, g)(rnd.randrange(n))
    return qc


def test_transpiled_pairs_bound_is_small_and_sound():
    rnd = random.Random(11)
    for k in range(12):
        n = rnd.randint(2, 5)
        a = _rand_circ(n, rnd.randint(5, 40), rnd)
        for lvl in (2, 3):
            b = transpile(a, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=lvl, seed_transpiler=k)
            if b.layout is not None and b.layout.final_layout is not None:
                continue
            b = _rt(b)
            d = dist(a, b)
            try:
                r = walk(n, gl(a), gl(b))
            except WalkFail:
                continue
            assert float(r['bound']) >= d - TOL, (float(r['bound']), d)
            assert float(r['bound']) < 1e-11


def test_mutants_bound_never_below_true_distance():
    rnd = random.Random(5)
    seen = 0
    for k in range(30):
        n = rnd.randint(2, 4)
        a = _rand_circ(n, rnd.randint(4, 25), rnd)
        b = a.copy()
        kind = k % 3
        if kind == 0 and len(b.data) > 1:
            del b.data[rnd.randrange(len(b.data))]
        elif kind == 1:
            b.rz(10.0 ** -rnd.randint(1, 13), rnd.randrange(n))
        else:
            b.cx(0, 1)
        d = dist(a, b)
        try:
            r = walk(n, gl(a), gl(b))
        except WalkFail:
            continue
        seen += 1
        assert float(r['bound']) >= d - TOL, (k, float(r['bound']), d)
    assert seen >= 20


def test_swaps_as_cx_and_wrong_permutations():
    rnd = random.Random(21)
    proved = 0
    for k in range(16):
        n = rnd.randint(2, 5)
        a = _rand_circ(n, rnd.randint(4, 20), rnd, gates=('h', 'cx', 'rz', 't', 'sx', 'cp', 'swap'))
        for _ in range(rnd.randint(1, 3)):
            x, y = rnd.sample(range(n), 2)
            a.swap(x, y)
        b = transpile(a, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=k % 4, seed_transpiler=k)
        if b.layout is not None and b.layout.final_layout is not None:
            continue
        b = _rt(b)
        cands = [b]
        c = b.copy()
        x, y = rnd.sample(range(n), 2)
        c.swap(x, y)
        cands.append(c)
        c2 = b.copy()
        x, y = rnd.sample(range(n), 2)
        c2.cx(x, y)
        c2.cx(y, x)
        c2.cx(x, y)
        cands.append(c2)
        for j, o in enumerate(cands):
            d = dist(a, o)
            try:
                r = walk(n, gl(a), gl(o))
            except WalkFail:
                continue
            assert float(r['bound']) >= d - TOL, (k, j, float(r['bound']), d)
            if j == 0 and float(r['bound']) < 1e-10:
                proved += 1
    assert proved >= 6


def test_large_identical_skeleton_and_permutation():
    n = 40
    a = QuantumCircuit(n)
    for j in range(n - 1, -1, -1):
        a.h(j)
        for k in range(j - 1, max(-1, j - 6), -1):
            a.cp(math.pi / 2 ** (j - k), j, k)
    for j in range(n // 2):
        a.swap(j, n - 1 - j)
    b = transpile(a, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=1)
    r = walk_texts(qasm2.dumps(a), qasm2.dumps(b))
    assert float(r['bound']) < 1e-11
    c = b.copy()
    c.rz(1e-3, 7)
    r2 = walk_texts(qasm2.dumps(a), qasm2.dumps(c))
    assert float(r2['bound']) >= 2 * math.sin(1e-3 / 4) * (1 - 1e-9)


def test_lower_bound_below_true_distance():
    n = 6
    a = QuantumCircuit(n)
    for j in range(n - 1, -1, -1):
        a.h(j)
        for k in range(j - 1, -1, -1):
            a.cp(math.pi / 2 ** (j - k), j, k)
    for drop in ([], [3], [3, 7], [1, 2, 5]):
        b = QuantumCircuit(n)
        cps = [i for i, ins in enumerate(a.data) if ins.operation.name == 'cp']
        dd = {cps[i] for i in drop if i < len(cps)}
        for i, ins in enumerate(a.data):
            if i not in dd:
                b.append(ins.operation, ins.qubits)
        d = dist(a, b)
        for bits in ((1,) * n, (0,) * n, (1, 0) * (n // 2)):
            lb = product_lower_bound(n, gl(a), gl(b), bits)
            assert lb is not None
            assert float(lb) <= d + TOL
        if not drop:
            assert float(product_lower_bound(n, gl(a), gl(b), (1,) * n)) < 1e-9


def test_lower_bound_entangled_prefix_x_basis_inputs():
    """GHZ-like prefix (cx chain) + QFT; the cx targets get |+> / |-> inputs so the state stays a product state"""
    n = 6
    rnd = random.Random(4)
    for trial in range(6):
        a = QuantumCircuit(n)
        a.h(0)
        for q in range(n - 1):
            a.cx(q, q + 1)
        for j in range(n - 1, -1, -1):
            a.h(j)
            for k in range(j - 1, -1, -1):
                a.cp(math.pi / 2 ** (j - k) * rnd.choice([1, 1.37]), j, k)
        b = QuantumCircuit(n)
        cps = [i for i, ins in enumerate(a.data) if ins.operation.name == 'cp']
        dd = set(rnd.sample(cps, trial % 4))
        for i, ins in enumerate(a.data):
            if i in dd:
                b.p(ins.operation.params[0] / 2, ins.qubits[0])
                b.p(ins.operation.params[0] / 2, ins.qubits[1])
            else:
                b.append(ins.operation, ins.qubits)
        d = dist(a, b)
        got = 0
        for bits in ((0,) + ('+',) * (n - 1), (1,) + ('-',) * (n - 1), ('+',) * n, ('-', '+') * (n // 2)):
            lb = product_lower_bound(n, gl(a), gl(b), bits)
            if lb is not None:
                got += 1
                assert float(lb) <= d + TOL, (trial, bits, float(lb), d)
        # without dropped phases the X-basis inputs keep a product state (the kickback branch of CX is used); with them
        # the tracker may refuse (phases on |+> make it non-basis after H), which is allowed: no bound, never a wrong one
        assert got >= 1 or trial % 4 != 0


def test_user_gate_with_standard_name_is_refused():
    t = ('OPENQASM 2.0;\ninclude "qelib1.inc";\ngate cx a, b { cz a, b; }\nqreg q[2];\nh q[0];\ncx q[0],q[1];\n')
    u = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nh q[0];\ncx q[0],q[1];\n'
    with pytest.raises(WalkFail):
        walk_texts(u, t)


def test_check_uses_walk_only_after_others_and_never_says_proved():
    from qoptct.check.core import check_texts
    n = 24
    a = QuantumCircuit(n)
    rnd = random.Random(3)
    for _ in range(3):
        for q in range(n):
            a.ry(rnd.uniform(-2, 2), q)
        for q in range(0, n - 1, 2):
            a.cx(q, q + 1)
            a.ry(rnd.uniform(-2, 2), q + 1)
            a.cx(q, q + 1)
    b = transpile(a, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=3, seed_transpiler=0)
    assert b.layout is None or b.layout.final_layout is None
    ta, tb = qasm2.dumps(a), qasm2.dumps(b)
    r = check_texts(ta, tb, eps='1e-10', refute=False)
    assert r['status'] in ('PROVED-WITHIN-EPS', 'UNKNOWN')
    if r['status'] == 'PROVED-WITHIN-EPS':
        assert float(Fraction(r['bound']['total'])) <= 1e-10
    c = b.copy()
    c.rz(1e-6, 5)
    r2 = check_texts(ta, qasm2.dumps(c), eps='1e-10', refute=False)
    assert r2['status'] == 'UNKNOWN'
