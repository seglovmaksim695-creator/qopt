"""E6: rigorous proofs for circuits compiled to ECR / CZ chips (dense bound, exact native reading, Clifford+T runs)."""
import math
from fractions import Fraction

import numpy as np
import pytest
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import Gate
from qiskit.circuit.library import ECRGate, RZGate

from qoptct.hw import dense, formal as F
from qoptct.hw.check import maps_from_transpiled
from qoptct.hw.nativeproof import ecr_bound, ecr_clifford, exact_texts, native_exact, NativeRefused
from qoptct.hw.runs import rewrite_runs, word_table

LINE = [[i, i + 1] for i in range(6)] + [[i + 1, i] for i in range(6)]


def _ecr(qc, seed=1, level=1):
    tc = transpile(qc, basis_gates=["ecr", "rz", "sx", "x"], coupling_map=LINE, optimization_level=level, seed_transpiler=seed)
    init, fin = maps_from_transpiled(tc, qc.num_qubits)
    return tc, init, fin


def _toffoli_ish():
    qc = QuantumCircuit(3)
    qc.h(0)
    qc.ccx(0, 1, 2)
    qc.t(1)
    qc.cx(2, 0)
    qc.rz(0.37, 2)
    qc.cp(math.pi / 8, 0, 2)
    return qc


def test_enclosure_of_every_library_gate():
    from qoptct.rot.qasm import GATES, _qk_classes
    rng = np.random.default_rng(7)
    for nm, cls in _qk_classes().items():
        g = cls(*[float(x) for x in rng.uniform(-7, 7, GATES[nm][0])])
        dg = dense.gate_enclosure(nm, tuple(float(p) for p in g.params), np.array(g.to_matrix(), complex))
        assert 0 <= dg < Fraction(1, 10 ** 14), nm


def test_enclosure_refuses_a_wrong_matrix():
    bad = np.array(RZGate(0.3).to_matrix(), complex)
    bad[1, 1] *= np.exp(1e-9j)
    with pytest.raises(dense.DenseRefused):
        dense.gate_enclosure("rz", (0.3000001,), bad)
    with pytest.raises(dense.DenseRefused):                      # a parameter-free "gate" with an entry that is no library constant
        dense.gate_enclosure("h", (), np.array([[0.6, 0.8], [0.8, -0.6]], complex))


def test_ecr_is_the_clifford_circuit():
    assert ecr_bound() < Fraction(1, 10 ** 13)
    a = QuantumCircuit(2)
    a.append(ECRGate(), [0, 1])
    r = QuantumCircuit(2)
    r.append(ECRGate(), [1, 0])                                   # the other direction is a different gate
    assert dense.dense_bound(a, r, [0, 1], [0, 1])["bound"] > Fraction(1, 10)
    assert dense.dense_bound(a, ecr_clifford(), [0, 1], [1, 0])["bound"] > Fraction(1, 10)


def test_dense_proves_ecr_output_with_layout():
    qc = _toffoli_ish()
    tc, init, fin = _ecr(qc)
    info = {}
    assert F.verify_formal(qc, tc, init, fin, info=info) == (True, "proved-within-eps") and info["method"] == "dense"
    assert info["dense"]["bound_upper"] < 1e-10
    # wrong layout, wrong direction of one ECR, dirty ancilla: never proved
    if len(set(fin)) > 1:
        f2 = list(fin)
        f2[0], f2[1] = f2[1], f2[0]
        assert not F.verify_formal(qc, tc, init, f2)[1].startswith("proved")
        assert F.dense_label(qc, tc, init, f2) is None and F.rot_proof(qc, tc, init, f2) is None
    j = next(i for i, ins in enumerate(tc.data) if ins.operation.name == "ecr")
    bad = tc.copy_empty_like()
    for i, ins in enumerate(tc.data):
        bad.append(ins.operation, ins.qubits[::-1] if i == j else ins.qubits)
    assert not F.verify_formal(qc, bad, init, fin)[1].startswith("proved")
    assert F.dense_label(qc, bad, init, fin) is None and F.rot_proof(qc, bad, init, fin) is None
    dirty = tc.copy()
    dirty.x(max(set(range(7)) - set(fin)))
    assert not F.verify_formal(qc, dirty, init, fin)[1].startswith("proved")


@pytest.mark.parametrize("delta,may_prove", [(1e-3, False), (1e-6, False), (1e-8, False), (2.4e-9, False), (1.6e-9, None), (1e-11, True)])
def test_angle_shift_around_eps(delta, may_prove):
    """an extra rz(delta) changes the circuit by exactly 2 sin(delta / 4): above eps = 1e-9 it is never proved.  Just below eps
    (delta = 1.6e-9, distance 0.8e-9) the statement is true but the dense bound (Frobenius norm over 8 columns) may be above eps:
    any answer is right there."""
    qc = _toffoli_ish()
    tc, init, fin = _ecr(qc)
    m = tc.copy()
    m.rz(delta, fin[0])
    lab = F.dense_label(qc, m, init, fin)
    rot = F.rot_proof(qc, m, init, fin, budget=10.0)
    if may_prove is None:
        assert lab in ("proved-within-eps", None) and rot in ("proved-within-eps", None)
    elif may_prove:
        assert lab == "proved-within-eps"                 # a true statement far below eps: the dense bound sees it
    else:
        assert lab is None and rot is None
        assert not F.verify_formal(qc, m, init, fin)[1].startswith("proved")


def test_spoofed_classes_are_not_library_gates():
    qc = _toffoli_ish()
    tc, init, fin = _ecr(qc)
    for name, nq, body in (("ecr", 2, "cx"), ("sx", 1, "h"), ("rz", 1, "rz+")):
        j = next(i for i, ins in enumerate(tc.data) if ins.operation.name == name)
        th = [float(p) for p in tc.data[j].operation.params]
        g = Gate(name, nq, th)
        d = QuantumCircuit(nq)
        if body == "cx":
            d.cx(0, 1)
        elif body == "h":
            d.h(0)
        else:
            d.rz(th[0] + 0.1, 0)
        g.definition = d
        bad = tc.copy_empty_like()
        for i, ins in enumerate(tc.data):
            bad.append(g if i == j else ins.operation, ins.qubits)
        assert F.dense_label(qc, bad, init, fin) is None, name          # the definition is read: a different circuit
        assert F.rot_proof(qc, bad, init, fin) is None, name            # compiled side: only exact native classes
        assert not F.verify_formal(qc, bad, init, fin)[1].startswith("proved"), name
        with pytest.raises(NativeRefused):
            native_exact(bad)
    # a user gate called "ecr" whose body IS the Clifford circuit of ECR is a correct circuit: the dense route reads its definition
    j = next(i for i, ins in enumerate(tc.data) if ins.operation.name == "ecr")
    g = Gate("ecr", 2, [])
    g.definition = ecr_clifford()
    good = tc.copy_empty_like()
    for i, ins in enumerate(tc.data):
        good.append(g if i == j else ins.operation, ins.qubits)
    assert F.dense_label(qc, good, init, fin) == "proved-within-eps" and F.rot_proof(qc, good, init, fin) is None


def test_hole_h1_pi_snapping():
    """E6-H1: 4000 x rz(pi/2 + 2e-12) against 4000 x rz(pi/2) differ by 4e-9 > eps.  HW3's route (qasm2.dumps) printed pi/2 and
    answered proved-within-eps."""
    n_rep, d = 4000, 2e-12
    lg, cp = QuantumCircuit(2), QuantumCircuit(2)
    lg.cx(0, 1)
    cp.cx(0, 1)
    for _ in range(n_rep):
        lg.rz(math.pi / 2, 0)
        cp.rz(math.pi / 2 + d, 0)
    assert 2 * abs(math.sin(n_rep * d / 4)) > 3e-9
    assert F.dense_label(lg, cp, [0, 1], [0, 1]) is None
    assert F.rot_proof(lg, cp, [0, 1], [0, 1]) is None
    assert not F.verify_formal(lg, cp, [0, 1], [0, 1])[1].startswith("proved")
    b = dense.dense_bound(lg, cp, [0, 1], [0, 1])["bound"]
    assert Fraction(79, 10 ** 10) < b < Fraction(81, 10 ** 10)          # Frobenius norm over 4 columns: 2 x 4.0e-9
    # the exact texts keep the angle
    A, B, _, _ = F.build_pair(lg, cp, [0, 1], [0, 1])
    ta, tb, extra = exact_texts(A, B)
    assert extra == 0 and repr(math.pi / 2 + d) in tb and "pi/2" not in tb


def test_runs_become_clifford_t_words_with_a_bound():
    assert len(word_table(4)) >= 24 * (3 * 2 ** 4 - 2)             # all Clifford+T matrices with at most 4 T gates
    qc = QuantumCircuit(1)
    qc.h(0)
    qc.t(0)
    qc.h(0)
    qc.t(0)
    qc.s(0)
    qc.h(0)
    tc = transpile(qc, basis_gates=["rz", "sx", "x"], optimization_level=1)
    angles = [float(i.operation.params[0]) for i in tc.data if i.operation.name == "rz"]
    assert any(abs(a / (math.pi / 4) - round(a / (math.pi / 4))) > 1e-6 for a in angles)       # Euler angles, no fractions of pi
    out, bound, count = rewrite_runs(tc)
    assert count == 1 and 0 <= bound < Fraction(1, 10 ** 13) and {i.operation.name for i in out.data} <= {"h", "s", "t"}
    assert dense.dense_bound(qc, out, [0], [0])["bound"] < Fraction(1, 10 ** 12)
    # a generic angle has no word: the run is left untouched; so is a run moved by 1e-9
    g = QuantumCircuit(1)
    g.rz(0.123, 0)
    g.sx(0)
    g.rz(1.1, 0)
    assert rewrite_runs(g)[2] == 0
    near = tc.copy()
    near.rz(1e-9, 0)
    assert rewrite_runs(near)[2] == 0


def test_symbolic_route_on_ecr_output_of_a_clifford_t_circuit():
    qc = QuantumCircuit(3)
    qc.h(2)
    qc.cx(1, 2)
    qc.tdg(2)
    qc.cx(0, 2)
    qc.t(2)
    qc.cx(1, 2)
    qc.tdg(2)
    qc.cx(0, 2)
    qc.t(1)
    qc.t(2)
    qc.h(2)
    tc, init, fin = _ecr(qc, level=3)
    assert F.dense_label(qc, tc, init, fin) == "proved-within-eps"
    assert F.rot_proof(qc, tc, init, fin) in ("proved-within-eps", None)        # never proved-exact: the ECR bound is added


def test_dense_refuses_measurements_and_large_circuits():
    qc = QuantumCircuit(2, 1)
    qc.h(0)
    qc.measure(0, 0)
    c2 = QuantumCircuit(2)
    c2.h(0)
    assert F.dense_label(c2, qc, [0, 1], [0, 1]) is None
    big = QuantumCircuit(13)
    big.h(range(13))
    info = {}
    assert dense.dense_proof(big, big, list(range(13)), list(range(13)), info=info) is None and "too large" in info["refused"]


def test_dense_bound_against_an_independent_operator_distance():
    """the rigorous bound is never below the distance computed independently with qiskit.quantum_info.Operator (no routing: all on
    4 qubits), and it is tiny for the transpiled circuit itself"""
    from qiskit.circuit.random import random_circuit
    from qiskit.quantum_info import Operator
    for seed in range(4):
        qc = random_circuit(4, 6, max_operands=3, seed=seed)
        tc = transpile(qc, basis_gates=["ecr", "rz", "sx", "x"], optimization_level=1, seed_transpiler=seed)
        ident = list(range(4))
        assert dense.dense_bound(qc, tc, ident, ident)["bound"] < Fraction(1, 10 ** 10)
        for delta in (1e-3, 1e-7):
            m = tc.copy()
            m.rz(delta, seed % 4)
            m.sx(seed % 4)
            ref = qc.copy()
            ref.sx(seed % 4)
            ua, ub = Operator(ref).data, Operator(m).data
            t = np.vdot(ua, ub)
            true = float(np.linalg.norm(ub - (t / abs(t)) * ua, 2))
            b = float(dense.dense_bound(ref, m, ident, ident)["bound"])
            assert true * (1 - 1e-6) - 1e-13 <= b <= 4.1 * true + 1e-11       # Frobenius over 16 columns: at most 4 times the norm
