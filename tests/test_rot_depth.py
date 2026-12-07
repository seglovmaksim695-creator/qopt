# SPDX-License-Identifier: Apache-2.0
"""D1: depth tools (qoptct.rot.depth), tree ladders, --objective."""
import random
from fractions import Fraction

import numpy as np
import pytest

from qoptct.rot.cli import fold_text, optimize_text, pauli_text
from qoptct.rot.depth import check_permutation, gate_depth, ladder_tree, schedule, wire_types


def _types(k):
    return wire_types(k[0], len(k[1]))


def _wires(k):
    return k[1]


def _rand_gates(rng, n, m):
    out = []
    for _ in range(m):
        r = rng.random()
        if r < 0.4:
            a, b = rng.sample(range(n), 2)
            out.append(('cx', (a, b)))
        elif r < 0.7:
            out.append((rng.choice(['p', 'z', 's', 'rz']), (rng.randrange(n),)))
        elif r < 0.85:
            out.append(('x', (rng.randrange(n),)))
        else:
            out.append(('h', (rng.randrange(n),)))
    return out


def _unitary(gates, n):
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Operator
    qc = QuantumCircuit(n)
    for i, (nm, ws) in enumerate(gates):
        th = 0.3 + 0.1 * (hash((nm, ws)) % 7)
        {'cx': lambda: qc.cx(*ws), 'p': lambda: qc.p(th, *ws), 'z': lambda: qc.z(*ws), 's': lambda: qc.s(*ws),
         'rz': lambda: qc.rz(th, *ws), 'x': lambda: qc.x(*ws), 'h': lambda: qc.h(*ws)}[nm]()
    return Operator(qc).data


def test_schedule_is_commuting_permutation_and_same_unitary():
    rng = random.Random(3)
    for _ in range(40):
        g = _rand_gates(rng, 4, 30)
        s = schedule(g)
        assert sorted(s) == sorted(g)
        assert check_permutation(g, s, _wires, _types)
        np.testing.assert_allclose(_unitary(g, 4), _unitary(s, 4), atol=1e-9)


def test_check_permutation_rejects_noncommuting_exchange():
    g = [('cx', (0, 1)), ('h', (1,)), ('p', (1,)), ('cx', (1, 2))]
    assert check_permutation(g, g, _wires, _types)
    assert not check_permutation(g, [g[1], g[0], g[2], g[3]], _wires, _types)      # cx / h on wire 1
    assert not check_permutation(g, [g[0], g[2], g[1], g[3]], _wires, _types)      # h / p
    assert not check_permutation(g, g[:3], _wires, _types)                         # a gate missing
    assert not check_permutation(g, g[:3] + [('cx', (2, 1))], _wires, _types)      # a gate changed
    h = [('cx', (0, 1)), ('cx', (1, 0))]
    assert not check_permutation(h, h[::-1], _wires, _types)                       # control vs target
    k = [('cx', (0, 1)), ('cx', (0, 2)), ('p', (0,))]
    assert check_permutation(k, [k[2], k[1], k[0]], _wires, _types)                # shared control: all commute


def test_ladder_tree_parity_and_depth():
    for k in range(2, 17):
        qs = list(range(k))
        ops, t = ladder_tree(qs)
        assert len(ops) == k - 1
        rows = [1 << q for q in range(k)]
        for c, tg in ops:
            rows[tg] ^= rows[c]
        assert rows[t] == (1 << k) - 1
        assert gate_depth([('cx', o) for o in ops]) <= (k - 1).bit_length()


QAOA = """OPENQASM 2.0;
include "qelib1.inc";
qreg q[6];
h q[0];h q[1];h q[2];h q[3];h q[4];h q[5];
cx q[0],q[1]; rz(0.3) q[1]; cx q[0],q[1];
cx q[2],q[3]; rz(0.4) q[3]; cx q[2],q[3];
cx q[4],q[5]; rz(0.5) q[5]; cx q[4],q[5];
cx q[1],q[2]; rz(0.6) q[2]; cx q[1],q[2];
cx q[3],q[4]; rz(0.7) q[4]; cx q[3],q[4];
cx q[0],q[5]; rz(0.8) q[5]; cx q[0],q[5];
rx(0.9) q[0];rx(0.9) q[1];rx(0.9) q[2];rx(0.9) q[3];rx(0.9) q[4];rx(0.9) q[5];
"""


def _qk(text):
    import qiskit.qasm2 as q2
    return q2.loads(text, custom_instructions=q2.LEGACY_CUSTOM_INSTRUCTIONS)


def _same(a, b):
    from qiskit.quantum_info import Operator
    A, B = Operator(_qk(a)).data, Operator(_qk(b)).data
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return np.allclose(B, ph * A, atol=1e-8)


@pytest.mark.parametrize('obj', ['cx', 'depth', 'balanced'])
def test_optimize_objectives_proved_and_cx_not_worse(obj):
    from qoptct.rot.cli import optimize_text as ot
    old, rold = fold_text(QAOA, xform=None, named=True)
    out, rep = ot(QAOA, objective=obj)
    assert out is not None and rep['status'] == 'PROVED'
    assert _same(QAOA, out)
    assert rep['after']['cx_total'] <= rep['before']['cx_total']
    assert rep['depth_written'] <= rold['depth_written']


def test_default_matches_cx_objective():
    a, ra = optimize_text(QAOA)
    b, rb = optimize_text(QAOA, objective='cx')
    assert a == b


def test_multi_wire_phase_tree_ladder_proved():
    """A phase prim on 8 wires: the tree ladder has the same CX count, a smaller depth, and is PROVED by the normal prover."""
    from qoptct.rot.angle import Ang
    from qoptct.rot.qasm import dumps, loads, prims_to_circ
    from qoptct.rot.sympath import prove
    prims = [('h', 0), ('ph', (0, 1, 2, 3, 4, 5, 6, 7), Ang.pi(Fraction(1, 7)))]
    star = prims_to_circ(8, prims, 'p', ladder='star')
    tree = prims_to_circ(8, prims, 'p', ladder='tree')
    assert sum(g[0] == 'cx' for g in star.gates) == sum(g[0] == 'cx' for g in tree.gates) == 14
    assert gate_depth(tree.gates) < gate_depth(star.gates)
    n, ref = loads(dumps(star, 3), snap=False).prims()
    n2, got = loads(dumps(tree, 3), snap=False).prims()
    assert prove(n, got, ref, 30.0)['verdict'] == 'PROVED'


def test_pauli_objective_depth_proved():
    out, rep = pauli_text(QAOA, pauli_budget=20.0, objective='depth')
    assert out is not None and _same(QAOA, out)
    assert rep['after']['cx_total'] <= rep['before']['cx_total']


def test_schedule_text_canary_changed_gate_rejected(monkeypatch):
    """schedule_text must not return a text whose gate multiset or order is not a commuting permutation."""
    import qoptct.rot.depth as D
    real = D.schedule

    def bad(gates, *a, **k):
        s = list(real(gates, *a, **k))
        for i in range(len(s) - 1):                     # exchange two NON-commuting gates
            if set(s[i][1]) & set(s[i + 1][1]) and _types(s[i]) != _types(s[i + 1]):
                s[i], s[i + 1] = s[i + 1], s[i]
                return s
        return s
    monkeypatch.setattr(D, 'schedule', bad)
    txt, info = D.schedule_text(QAOA, False)
    assert txt is None or _same(QAOA, txt) is True


def test_schedule_text_keeps_terminal_measurements():
    import qiskit.qasm2 as q2
    import qoptct.rot.depth as D
    src = QAOA.replace('qreg q[6];', 'qreg q[6];\ncreg c[6];') + ''.join('measure q[%d] -> c[%d];\n' % (i, i) for i in range(6))
    txt, info = D.schedule_text(src, False)
    if txt is not None:
        assert txt.count('measure') == 6
        qa, qb = q2.loads(src, custom_instructions=q2.LEGACY_CUSTOM_INSTRUCTIONS), q2.loads(txt, custom_instructions=q2.LEGACY_CUSTOM_INSTRUCTIONS)
        assert qb.remove_final_measurements(inplace=False).depth() <= qa.remove_final_measurements(inplace=False).depth()
        assert _same(src.replace('creg c[6];', '').replace(''.join('measure q[%d] -> c[%d];\n' % (i, i) for i in range(6)), ''),
                     txt.replace('creg c[6];', '').replace('measure q[0] -> c[0];\n', '').replace('measure q[1] -> c[1];\n', '')
                     .replace('measure q[2] -> c[2];\n', '').replace('measure q[3] -> c[3];\n', '')
                     .replace('measure q[4] -> c[4];\n', '').replace('measure q[5] -> c[5];\n', ''))
    else:
        assert 'why' not in info or 'tail' not in info['why']
