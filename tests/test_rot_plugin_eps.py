"""M4: QoptRotPass labels. proved-exact only for a zero bound; otherwise proved-within-eps with a rigorous number eps
(qoptct.rot.epsilon) that is >= the true distance; no strict bound / bound above max_eps -> the run is not replaced."""
import math
from fractions import Fraction

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager

from qoptct.qiskit_qopt import QoptRotPass
from qoptct.rot.angle import Ang

NOISE = 4e-15      # float noise of the dense Operator check itself


def true_distance(a, b):
    """min over a global phase of the operator norm ||A - e^{i phi} B|| (dense, float): with M = B^+ A (unitary) it is
    max_j |e^{i t_j} - e^{i phi}| over the eigenphases t_j; the best phi is the middle of the smallest arc holding all t_j."""
    M = Operator(b).data.conj().T @ Operator(a).data
    t = np.sort(np.angle(np.linalg.eigvals(M)))
    gaps = np.diff(np.concatenate([t, [t[0] + 2 * np.pi]]))
    width = 2 * np.pi - float(gaps.max())          # smallest arc that holds every eigenphase
    return 2 * math.sin(width / 4)


def rounded_circuit():
    """Qiskit-style floats: angles that are a few ulp away from multiples of pi/4 (what O3 leaves behind)."""
    qc = QuantumCircuit(3)
    for q in range(3):
        for k in range(6):
            qc.rz(math.pi / 4 + 1e-15 * (k + 1), q)
            qc.rz(0.3 + 0.01 * k, q)
        qc.h(q); qc.cx(q, (q + 1) % 3)
    return qc


def test_rounded_angles_give_within_eps_with_valid_bound():
    qc = rounded_circuit()
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] >= 1
    assert p.last['verification'] == 'proved-within-eps'
    eps = p.last['epsilon']
    assert 0 < eps <= 1e-12
    assert true_distance(qc, out) <= eps + NOISE


def test_exact_only_when_bound_is_zero():
    a = Parameter('a')
    qc = QuantumCircuit(2)
    qc.rz(a, 0); qc.rz(a, 0); qc.cx(0, 1); qc.cx(0, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] == 1
    if p.last['verification'] == 'proved-exact':
        assert p.last['epsilon'] == 0.0
    else:
        assert p.last['verification'] == 'proved-within-eps' and p.last['epsilon'] > 0


def test_threshold_refuses():
    qc = rounded_circuit()
    p = QoptRotPass(max_eps='1e-18')
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] == 0 and p.last['verification'] is None
    assert out == qc


def _perturb_written_circuit(monkeypatch, delta):
    """Canary: the circuit handed back to Qiskit has one angle moved by delta (after the exact optimizer output)."""
    import qoptct.rot.qasm as rq
    orig = rq.to_qiskit_circ

    def bad(circ, symbols=None, wrec=None):
        qc = orig(circ, symbols=symbols, wrec=wrec)
        for ins in qc.data:
            if ins.operation.name in ('p', 'rz') and not ins.operation.params[0].__class__.__name__.startswith('Parameter'):
                try:
                    ins.operation.params[0] = float(ins.operation.params[0]) + delta
                    break
                except TypeError:
                    continue
        return qc
    monkeypatch.setattr(rq, 'to_qiskit_circ', bad)


def test_canary_angle_changed_by_1e6_is_not_proved(monkeypatch):
    qc = rounded_circuit()
    _perturb_written_circuit(monkeypatch, 1e-6)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] == 0 and p.last['verification'] is None
    assert out == qc


def test_canary_large_threshold_reports_honest_eps(monkeypatch):
    qc = rounded_circuit()
    _perturb_written_circuit(monkeypatch, 1e-6)
    p = QoptRotPass(max_eps='1e-3')
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] >= 1 and p.last['verification'] == 'proved-within-eps'
    d = true_distance(qc, out)
    assert d > 1e-8                       # the change is real ...
    assert p.last['epsilon'] >= d - NOISE  # ... and the bound admits it
    assert p.last['epsilon'] >= 4e-7       # about delta/2


def test_canary_perturbed_exact_twin_not_proved(monkeypatch):
    """the optimizer itself returns a wrong circuit (angle +1e-6): the exact twin is not equal -> not proved."""
    import qoptct.rot.opt as ro
    orig = ro.optimize_prims

    def bad(n, prims, **kw):
        out = list(orig(n, prims, **kw))
        for i, pr in enumerate(out):
            if pr[0] == 'ph' and not pr[-1].is_clifford():
                out[i] = pr[:-1] + (pr[-1] + Ang({'rad': Fraction(1, 10 ** 6)}),)
                break
        return out
    monkeypatch.setattr(ro, 'optimize_prims', bad)
    qc = rounded_circuit()
    p = QoptRotPass()                      # default max_eps 1e-12: not proved
    out = PassManager([p]).run(qc)
    assert p.last['replaced'] == 0 and p.last['verification'] is None
    assert out == qc
    p = QoptRotPass(max_eps='1e-3')        # the frame prover may give a rigorous bound for a changed angle: it must hold
    out = PassManager([p]).run(qc)
    if p.last['replaced']:
        assert p.last['verification'] == 'proved-within-eps'
        assert p.last['epsilon'] >= true_distance(qc, out) - NOISE
        assert p.last['epsilon'] >= 4e-7
