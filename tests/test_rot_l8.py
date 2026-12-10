# SPDX-License-Identifier: Apache-2.0
"""L8: blocks on three wires (cert3 / blocks3), the exact check of named gates, the --best selection rule."""
import math
import random
from fractions import Fraction

import numpy as np
import pytest

qiskit = pytest.importorskip('qiskit')

from qoptct.rot.blockcert import CertError, gate_list  # noqa: E402
from qoptct.rot.blocks import read_text  # noqa: E402
from qoptct.rot.cert3 import block_bound3, certify3, exact_equal  # noqa: E402

G1 = ['h', 'x', 'y', 'z', 's', 'sdg', 't', 'tdg', 'sx', 'sxdg']


def _np_matrix(gates, qubits):
    """Independent numpy matrix of a gate list (wire qubits[0] most significant)."""
    from qiskit.circuit.library import standard_gates as sg
    from qiskit.quantum_info import Operator
    tab = dict(h=sg.HGate, x=sg.XGate, y=sg.YGate, z=sg.ZGate, s=sg.SGate, sdg=sg.SdgGate, t=sg.TGate, tdg=sg.TdgGate,
               sx=sg.SXGate, sxdg=sg.SXdgGate, rz=sg.RZGate, ry=sg.RYGate, rx=sg.RXGate, p=sg.PhaseGate, u=sg.UGate)
    n = len(qubits)
    M = np.eye(1 << n, dtype=complex)
    for name, ws, prm in gates:
        loc = [qubits.index(w) for w in ws]
        if len(loc) == 1:
            g = Operator(tab[name](*prm)).data
            parts = [np.eye(2)] * n
            parts[loc[0]] = g
            F = parts[0]
            for p in parts[1:]:
                F = np.kron(F, p)
        else:
            F = np.zeros((1 << n, 1 << n))
            a, b = (n - 1 - loc[0]), (n - 1 - loc[1])
            for i in range(1 << n):
                if name == 'cx':
                    F[i ^ (((i >> a) & 1) << b), i] = 1
                elif name == 'cz':
                    F[i, i] = -1 if ((i >> a) & 1 and (i >> b) & 1) else 1
                else:
                    x, y = (i >> a) & 1, (i >> b) & 1
                    j = i & ~(1 << a) & ~(1 << b) | (y << a) | (x << b)
                    F[j, i] = 1
        M = F @ M
    return M


def _true_dist(A, B):
    ev = np.linalg.eigvals(A @ B.conj().T)
    th = np.sort(np.angle(ev) % (2 * math.pi))
    gaps = np.diff(np.concatenate([th, [th[0] + 2 * math.pi]]))
    span = 2 * math.pi - gaps.max()
    return 2 * math.sin(span / 4)


def _rand_gates(rng, n, wires=(0, 1, 2), params=True):
    out = []
    for _ in range(n):
        k = rng.random()
        if k < 0.4:
            a, b = rng.sample(wires, 2)
            out.append((rng.choice(['cx', 'cx', 'cz', 'swap']), (a, b), ()))
        elif k < 0.7 or not params:
            out.append((rng.choice(G1), (rng.choice(wires),), ()))
        else:
            nm = rng.choice(['rz', 'ry', 'rx', 'p', 'u'])
            out.append((nm, (rng.choice(wires),), tuple(rng.uniform(-4, 4) for _ in range(3 if nm == 'u' else 1))))
    return out


def test_ball_bound_three_wires_is_an_upper_bound():
    rng = random.Random(5)
    for _ in range(40):
        a, b = _rand_gates(rng, 12), _rand_gates(rng, 12)
        bnd = block_bound3(a, b, (0, 1, 2))
        true = _true_dist(_np_matrix(a, [0, 1, 2]), _np_matrix(b, [0, 1, 2]))
        assert float(bnd) >= true - 1e-12
    for _ in range(20):                                   # equal up to a phase: tiny bound
        a = _rand_gates(rng, 14)
        b = a + [('rz', (1,), (0.3,)), ('p', (1,), (-0.3,))]
        assert block_bound3(a, b, (0, 1, 2)) < Fraction(1, 10 ** 30)


def test_small_angle_difference_is_seen():
    rng = random.Random(6)
    for d in (1e-6, 1e-8, 1e-10):
        a = _rand_gates(rng, 10) + [('rz', (2,), (0.7,))]
        b = a[:-1] + [('rz', (2,), (0.7 + d,))]
        bnd = float(block_bound3(a, b, (0, 1, 2)))
        assert 0.2 * d < bnd < 2 * d


def test_exact_equal_named_gates():
    rng = random.Random(7)
    for _ in range(30):
        a = _rand_gates(rng, 14, params=False)
        A = _np_matrix(a, [0, 1, 2])
        b = _rand_gates(rng, 14, params=False)
        B = _np_matrix(b, [0, 1, 2])
        same = _true_dist(A, B) < 1e-9
        assert exact_equal(a, b, (0, 1, 2)) == same
        # a known identity appended: still exactly equal, and the bound is exactly 0
        c = a + [('h', (1,), ()), ('z', (1,), ()), ('h', (1,), ()), ('x', (1,), ()), ('s', (0,), ()), ('s', (0,), ()),
                 ('z', (0,), ())]
        assert exact_equal(a, c, (0, 1, 2))
        assert block_bound3(a, c, (0, 1, 2)) == 0
        # one wrong gate: never "exactly equal"
        d = list(c)
        d.insert(rng.randrange(len(d)), ('t', (rng.choice([0, 1, 2]),), ()))
        assert not exact_equal(a, d, (0, 1, 2))
        assert block_bound3(a, d, (0, 1, 2)) > Fraction(1, 10)
    assert not exact_equal([('rz', (0,), (0.0,))], [], (0,))          # parameters: never the exact path
    assert exact_equal([('cx', (0, 1), ()), ('cx', (1, 0), ()), ('cx', (0, 1), ())], [('swap', (0, 1), ())], (0, 1))
    assert not exact_equal([('cx', (0, 1), ())], [('cx', (1, 0), ())], (0, 1))


def _gl(gates, n=4):
    return [(nm, w, (), tuple(float(p) for p in prm), '') for nm, w, prm in gates]


def test_certify3_structure():
    mid = _gl([('cx', (0, 1), ()), ('cx', (1, 2), ()), ('h', (3,), ()), ('cx', (0, 2), ()), ('t', (3,), ())])
    fin = _gl([('h', (3,), ()), ('cx', (0, 1), ()), ('cx', (1, 2), ()), ('cx', (0, 2), ()), ('t', (3,), ())])
    r = certify3(mid, fin, [([0, 1, 3], 3)], 4, 4)
    assert r['total'] == 0 and r['exact'] == 1
    # a foreign gate between the members on a block wire
    mid2 = _gl([('cx', (0, 1), ()), ('h', (1,), ()), ('cx', (1, 2), ())])
    with pytest.raises(CertError):
        certify3(mid2, mid2, [([0, 2], 2)], 4, 4)
    # four wires
    mid3 = _gl([('cx', (0, 1), ()), ('cx', (2, 3), ()), ('cx', (1, 2), ())])
    with pytest.raises(CertError):
        certify3(mid3, mid3, [([0, 1, 2], 3)], 4, 4)
    # unchanged gate altered outside the plan
    fin4 = _gl([('h', (3,), ()), ('cx', (0, 1), ()), ('cx', (1, 2), ()), ('cx', (0, 2), ()), ('tdg', (3,), ())])
    with pytest.raises(CertError):
        certify3(mid, fin4, [([0, 1, 3], 3)], 4, 4)
    # new block gate outside the block wires
    fin5 = _gl([('h', (3,), ()), ('cx', (0, 1), ()), ('cx', (1, 3), ()), ('cx', (0, 2), ()), ('t', (3,), ())])
    with pytest.raises(CertError):
        certify3(mid, fin5, [([0, 1, 3], 3)], 4, 4)
    # wrong block content: bound is large, never 0
    fin6 = _gl([('h', (3,), ()), ('cx', (0, 1), ()), ('cx', (2, 1), ()), ('cx', (0, 2), ()), ('t', (3,), ())])
    assert certify3(mid, fin6, [([0, 1, 3], 3)], 4, 4)['total'] > Fraction(1, 10)
    # measured / conditioned member
    mid7 = [('cx', (0, 1), (), (), ''), ('h', (1,), (0,), (), '')]
    with pytest.raises(CertError):
        certify3(mid7, mid7, [([0, 1], 2)], 4, 4)
    with pytest.raises(CertError):
        certify3(mid, fin, [([0, 1, 3], 3)], 4, 5)


def _op_equal(a, b, tol=1e-9):
    from qiskit.quantum_info import Operator
    A, B = Operator(a).data, Operator(b).data
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return abs(abs(ph) - 1) < 1e-6 and np.allclose(B, ph * A, atol=tol)


def _roundtrip(qc):
    from qiskit import qasm2
    return read_text(qasm2.dumps(qc))


def test_blocks3_pass_numeric_and_clifford():
    from qiskit import QuantumCircuit
    from qoptct.rot.blocks3 import blocks3_pass
    q = QuantumCircuit(3)
    q.ccx(0, 1, 2)
    q.cx(0, 1)
    q.ccx(0, 1, 2)
    q = _roundtrip(q.decompose())
    out, plan, info = blocks3_pass(q)
    assert out is not None and info['numeric'] == 1 and info['cx_after'] < info['cx_before']
    qn = _roundtrip(out)
    r = certify3(gate_list(q), gate_list(qn), plan, 3, 3)
    assert r['total'] < Fraction(1, 10 ** 12)
    assert _op_equal(q, qn)
    c = QuantumCircuit(4)
    for a, b in [(0, 1), (1, 2), (0, 1), (1, 2), (0, 2), (2, 1), (1, 0), (0, 2)]:
        c.cx(a, b)
        c.h(b)
        c.s(a)
    c.cx(2, 3)
    c = _roundtrip(c)
    out, plan, info = blocks3_pass(c)
    assert out is not None and info['clifford'] == 1
    qn = _roundtrip(out)
    r = certify3(gate_list(c), gate_list(qn), plan, 4, 4)
    assert r['total'] == 0 and r['exact'] == 1                      # the Clifford block is proved exactly
    assert _op_equal(c, qn)
    assert dict(qn.count_ops()).get('cx', 0) < 9


def test_blocks3_corrupted_plan_is_refused_or_bounded():
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import RZGate
    from qoptct.rot.blocks3 import blocks3_pass
    q = QuantumCircuit(3)
    q.ccx(0, 1, 2)
    q.cx(0, 1)
    q.ccx(0, 1, 2)
    q = _roundtrip(q.decompose())
    out, plan, info = blocks3_pass(q)
    a = gate_list(q)
    bad = 0
    for k, ins in enumerate(out.data):
        if ins.operation.name != 'rz':
            continue
        o2 = out.copy()
        o2.data[k] = ins.replace(operation=RZGate(float(ins.operation.params[0]) + 1e-6))
        try:
            r = certify3(a, gate_list(_roundtrip(o2)), plan, 3, 3)
            assert r['total'] > Fraction(1, 10 ** 9)
        except CertError:
            pass
        bad += 1
    assert bad >= 3


def test_pick_rule():
    from qoptct.rot.best import _pick
    cands = [(70, 44, 'dev'), (65, 60, 'blk'), (69, 41, 'opt')]
    assert _pick(cands)[2] == 'blk'                              # default: the fewest CX
    assert _pick(cands, trade_depth=True)[2] == 'opt'            # the T1 rule: 4 CX given up for 19 levels
    assert _pick([(10, 5, 'a'), (10, 4, 'b')])[2] == 'b'


QFT_ADD = '''OPENQASM 2.0;
include "qelib1.inc";
qreg q[4];
h q[3]; cp(pi/2) q[3],q[2]; cp(pi/4) q[3],q[1]; h q[2]; cp(pi/2) q[2],q[1]; h q[1];
cp(pi) q[0],q[3]; cp(pi/2) q[0],q[2]; cp(pi) q[1],q[2];
ccx q[0],q[1],q[2]; cx q[0],q[1]; ccx q[0],q[1],q[2];
h q[1]; cp(-pi/2) q[2],q[1]; h q[2];
'''


def test_best_not_more_cx_than_blocks():
    from qoptct.rot.best import optimize_best_text
    from qoptct.rot.blocks import optimize_blocks_text
    from qoptct.rot.depth import count_text
    b_text, b_rep = optimize_blocks_text(QFT_ADD, None, 30.0)
    t_text, t_rep = optimize_best_text(QFT_ADD, None, 30.0)
    assert t_text is not None
    assert t_rep['status'] in ('PROVED', 'PROVED-WITHIN-EPS')
    if b_text is not None:
        assert count_text(t_text)[0] <= count_text(b_text)[0]
    assert _op_equal(read_text(QFT_ADD), read_text(t_text), 1e-8)
    if t_rep['status'] == 'PROVED-WITHIN-EPS':
        assert Fraction(str(t_rep['bound_upper'])) <= Fraction(1, 10 ** 9)
