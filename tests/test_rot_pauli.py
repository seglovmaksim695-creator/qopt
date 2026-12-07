# SPDX-License-Identifier: Apache-2.0
"""R7: Pauli-rotation resynthesis (qoptct.rot.paulisynth, `qoptct rot pauli`): proved outputs, canaries (a wrong
result is never PROVED), parameters kept, never more CX than `rot optimize`."""
import random

import numpy as np
import pytest

from qoptct.rot.angle import Ang
from qoptct.rot.cli import frame_prover, optimize_text, pauli_text
from qoptct.rot.opt import cx_cost
from qoptct.rot.paulisynth import best_resynth, frame_tableau, network, pauli_optimize, resynth
from qoptct.rot.qasm import loads

def _two_local(n=6, reps=3, seed=5):
    """full-entanglement TwoLocal (ry + CX on all pairs), as in MQT Bench vqe_two_local"""
    rng = random.Random(seed)
    L = ['OPENQASM 3.0;', 'include "stdgates.inc";', 'qubit[%d] q;' % n]
    for r in range(reps + 1):
        L += ['ry(%.6f) q[%d];' % (rng.uniform(-3, 3), i) for i in range(n)]
        if r < reps:
            L += ['cx q[%d], q[%d];' % (i, j) for j in range(n) for i in range(j)]
    return '\n'.join(L) + '\n'


TWO_LOCAL = _two_local()


def rand_qasm(n, m, seed, sym=False):
    rng = random.Random(seed)
    L = ['OPENQASM 3.0;', 'include "stdgates.inc";']
    if sym:
        L += ['input float[64] a%d;' % i for i in range(4)]
    L.append('qubit[%d] q;' % n)
    for _ in range(m):
        k = rng.random()
        a, b = rng.sample(range(n), 2)
        if k < 0.3:
            L.append('cx q[%d], q[%d];' % (a, b))
        elif k < 0.45:
            L.append('h q[%d];' % a)
        elif k < 0.55:
            L.append('s q[%d];' % a)
        else:
            g = rng.choice(['rz', 'rx', 'ry'])
            ang = ('a%d' % rng.randrange(4)) if sym and rng.random() < 0.5 else '%.6f' % rng.uniform(-3, 3)
            L.append('%s(%s) q[%d];' % (g, ang, a))
    return '\n'.join(L) + '\n'


def op_of(text, bind=None):
    import qiskit.qasm3 as q3
    from qiskit.quantum_info import Operator
    qc = q3.loads(text)
    qc.remove_final_measurements()
    if qc.parameters:
        qc = qc.assign_parameters({p: bind[p.name] for p in qc.parameters})
    return Operator(qc).data


def same_up_to_phase(A, B):
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return abs(abs(ph) - 1) < 1e-8 and np.allclose(B, ph * A, atol=1e-8)


def prims_of(text):
    return loads(text, terminal_measure='keep').prims()


@pytest.mark.parametrize('seed', range(8))
def test_resynth_proved_and_equal(seed):
    from qoptct.rot.circuit import to_qiskit
    from qiskit.quantum_info import Operator
    n, prims = prims_of(rand_qasm(4, 30, seed))
    for oc, order, split in ((True, 'time', True), (False, 'lex', True), (True, 'time', False), (False, 'lex', False)):
        if True:
            out = resynth(n, prims, optimize_count=oc, order=order, split=split)
            assert frame_prover(n, out, prims)['verdict'] == 'PROVED'
            A, B = Operator(to_qiskit(n, prims)).data, Operator(to_qiskit(n, out)).data
            assert same_up_to_phase(A, B)


def test_frame_tableau_roundtrip():
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Clifford
    from qoptct.rot.paulisynth import _gates_to_prims
    from qoptct.rot.pauliframe import frame_of
    rng = random.Random(3)
    qc = QuantumCircuit(3)
    for _ in range(25):
        g = rng.choice(['h', 's', 'cx', 'x', 'sdg'])
        if g == 'cx':
            qc.cx(*rng.sample(range(3), 2))
        else:
            getattr(qc, g)(rng.randrange(3))
    F, rots = network(3, _gates_to_prims(qc))       # s / sdg are Clifford rotations: moved into the frame
    assert rots == []
    assert frame_tableau(F) == Clifford(qc)
    F2, _ = frame_of(3, [p for p in _gates_to_prims(qc) if p[0] != 'ph'])
    qc2 = QuantumCircuit(3)
    for ins in qc.data:
        if ins.operation.name not in ('s', 'sdg'):
            qc2.append(ins)
    assert frame_tableau(F2) == Clifford(qc2)


@pytest.mark.parametrize('seed', range(6))
def test_canaries_never_proved(seed):
    n, prims = prims_of(rand_qasm(4, 30, 100 + seed))
    out = resynth(n, prims, split=bool(seed % 2))
    assert frame_prover(n, out, prims)['verdict'] == 'PROVED'
    # 1. a Clifford gate of the fix-up removed
    idx = [i for i, p in enumerate(out) if p[0] in ('h', 'cx')]
    bad = out[:idx[-1]] + out[idx[-1] + 1:]
    assert frame_prover(n, bad, prims)['verdict'] != 'PROVED'
    # 2. one rotation angle moved by 1e-9 rad
    j = [i for i, p in enumerate(out) if p[0] == 'ph' and not p[2].is_clifford()][0]
    bad = list(out)
    bad[j] = ('ph', out[j][1], out[j][2] + Ang({'rad': 1e-9}))
    assert frame_prover(n, bad, prims)['verdict'] != 'PROVED'
    # 3. the sign of one rotation flipped
    bad = list(out)
    bad[j] = ('ph', out[j][1], -out[j][2])
    assert frame_prover(n, bad, prims)['verdict'] != 'PROVED'
    # 4. an extra H at the start
    assert frame_prover(n, [('h', 0)] + out, prims)['verdict'] != 'PROVED'


def test_windows_help_two_local_and_text_is_proved():
    out_text, rep = pauli_text(TWO_LOCAL)
    assert out_text is not None and rep['status'] == 'PROVED'
    o_text, o_rep = optimize_text(TWO_LOCAL)
    assert rep['after']['cx_total'] <= o_rep['after']['cx_total']
    assert rep['stage'] in ('pauli', 'optimize-full') and 'pauli' in rep['candidates']
    assert rep['after']['cx_total'] == min(rep['candidates'].values()) < 45
    assert same_up_to_phase(op_of(TWO_LOCAL), op_of(out_text))
    assert rep['after']['arbitrary'] == rep['before']['arbitrary']


@pytest.mark.parametrize('seed', range(4))
def test_parameters_kept_and_equal(seed):
    text = rand_qasm(3, 25, 200 + seed, sym=True)
    out_text, rep = pauli_text(text)
    assert out_text is not None
    c_in, c_out = loads(text), loads(out_text)
    assert set(c_out.params) <= set(c_in.params)
    rng = random.Random(seed)
    bind = {'a%d' % i: rng.uniform(-3, 3) for i in range(4)}
    assert same_up_to_phase(op_of(text, bind), op_of(out_text, bind))


def test_never_more_cx_than_optimize_and_deterministic():
    for seed in range(5):
        text = rand_qasm(4, 25, 300 + seed)
        a, ra = pauli_text(text)
        b, rb = pauli_text(text)
        o, ro = optimize_text(text)
        assert a == b
        assert ra['after']['cx_total'] <= ro['after']['cx_total']


def test_cli_writes_input_back_when_not_proved(tmp_path, monkeypatch):
    """If the resynthesis produces a wrong circuit, the frame proof fails and the optimize result is used."""
    import qoptct.rot.paulisynth as ps
    real = ps.pauli_optimize_rounds

    def broken(n, prims, **kw):                 # a wrong result (an extra H) reaches the proof
        return [('h', 0)] + real(n, prims, **kw)
    monkeypatch.setattr(ps, 'pauli_optimize_rounds', broken)
    out_text, rep = pauli_text(TWO_LOCAL)
    assert rep['stage'] != 'pauli'
    assert 'pauli' not in rep['candidates']
    assert same_up_to_phase(op_of(TWO_LOCAL), op_of(out_text))


def test_network_is_normal_form():
    n, prims = prims_of(TWO_LOCAL)
    F, rots = network(n, prims)
    assert len(rots) == 24


def test_merge_across_commuting_rotations():
    """XX, ZZ, XX on the same pair: the two XX rotations commute with ZZ and merge (not visible to phase folding,
    which stops at H); the result keeps the merge (third start, selection by (CX, rotations))."""
    def xx(a):
        return 'h q[0]; h q[1]; cx q[0], q[1]; rz(%s) q[1]; cx q[0], q[1]; h q[0]; h q[1];\n' % a

    def zz(a, i, j):
        return 'cx q[%d], q[%d]; rz(%s) q[%d]; cx q[%d], q[%d];\n' % (i, j, a, j, i, j)
    text = ('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\n'
            + xx(0.3) + zz(0.7, 0, 1) + xx(0.2) + zz(0.4, 1, 2) + xx(1.1))
    out_text, rep = pauli_text(text)
    o_text, o_rep = optimize_text(text)
    assert rep['status'] == 'PROVED' and rep['stage'] == 'pauli'
    assert rep['after']['arbitrary'] < o_rep['after']['arbitrary']
    assert rep['after']['arbitrary'] == 4                 # XX(0.3+0.2), ZZ, ZZ, XX(1.1): the last XX meets ZZ(q1,q2)
    assert same_up_to_phase(op_of(text), op_of(out_text))
