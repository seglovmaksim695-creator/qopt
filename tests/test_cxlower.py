# SPDX-License-Identifier: Apache-2.0
"""Q1: exact two-qubit-gate lower bounds for  L1 * Clifford * L0  circuits (qoptct.rot.cxlower)."""
import random

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Gate
from qiskit.quantum_info import Operator

from qoptct.rot import cxlower

CLIFF1 = ('h', 's', 'sdg', 'x', 'y', 'z', 'sx', 'sxdg')


def rand_clifford(n, depth, rng):
    qc = QuantumCircuit(n)
    for _ in range(depth):
        if n > 1 and rng.random() < 0.5:
            a, b = rng.sample(range(n), 2)
            getattr(qc, rng.choice(('cx', 'cz', 'swap')))(a, b)
        else:
            getattr(qc, rng.choice(CLIFF1))(rng.randrange(n))
    return qc


def numeric_log2_osr(qc, k):
    """log2 OSR of the unitary across qubits {0..k-1} | rest (little-endian Qiskit order handled by reshaping)."""
    n = qc.num_qubits
    u = Operator(qc).data.reshape([2] * (2 * n))      # axes: out q_{n-1}..q_0, in q_{n-1}..q_0
    a = [n - 1 - q for q in range(k)] + [2 * n - 1 - q for q in range(k)]
    b = [ax for ax in range(2 * n) if ax not in a]
    m = np.transpose(u, a + b).reshape(4 ** k, -1)
    s = np.linalg.svd(m, compute_uv=False)
    r = int((s > 1e-9 * s[0]).sum())
    return int(round(np.log2(r)))


@pytest.mark.parametrize('seed', range(40))
def test_osr_matches_dense(seed):
    rng = random.Random(seed)
    n = rng.choice((2, 3, 4))
    qc = rand_clifford(n, rng.randrange(1, 14), rng)
    _, mid = cxlower.split_local_clifford(qc)
    rows = cxlower.images(n, mid)
    for k in range(1, n):
        assert cxlower.log2_osr(n, rows, range(k)) == numeric_log2_osr(qc, k)


@pytest.mark.parametrize('seed', range(40))
def test_components_match_product_structure(seed):
    rng = random.Random(1000 + seed)
    n = rng.choice((2, 3, 4))
    qc = rand_clifford(n, rng.randrange(1, 10), rng)
    _, mid = cxlower.split_local_clifford(qc)
    rows = cxlower.images(n, mid)
    comps = cxlower.components(n, rows)
    for mask in range(1, 2 ** n - 1):                  # product across side|rest  <=>  OSR == 1
        side = [q for q in range(n) if mask >> q & 1]
        splits = any(set(side) & set(c) and set(c) - set(side) for c in comps)
        assert (cxlower.log2_osr(n, rows, side) == 0) == (not splits)


def test_local_layers_any_angle_and_core_cx_chain():
    qc = QuantumCircuit(4)
    for q in range(4):
        qc.u(0.3 + q, 1.1, -0.7, q)
    for q in (2, 1, 0):
        qc.cx(q, q + 1)
    for q in range(4):
        qc.ry(0.123 * q, q)
    qc.measure_all()
    r = cxlower.lower_bound(qc)
    assert r['ok'] and r['all_to_all'] == 3 and r['line_cx'] == 3 and r['optimal_all'] and r['optimal_line']


def test_refuses_rotation_inside_core():
    qc = QuantumCircuit(2)
    qc.cx(0, 1)
    qc.rz(0.1, 1)
    qc.cx(0, 1)
    r = cxlower.lower_bound(qc)
    assert not r['ok']


def test_refuses_user_gate_named_cx():
    fake = QuantumCircuit(2, name='cx')
    fake.cz(0, 1)
    g = fake.to_gate()
    g.name = 'cx'
    qc = QuantumCircuit(3)
    qc.cx(0, 1)
    qc.append(g, [1, 2])
    qc.cx(0, 1)
    assert not cxlower.lower_bound(qc)['ok']


def test_refuses_gate_after_measure_and_open_control():
    qc = QuantumCircuit(2, 1)
    qc.cx(0, 1)
    qc.measure(0, 0)
    qc.h(0)
    assert not cxlower.lower_bound(qc)['ok']
    qc2 = QuantumCircuit(2)
    qc2.cx(0, 1, ctrl_state=0)
    qc2.cx(0, 1)
    assert not cxlower.lower_bound(qc2)['ok']


def test_redundant_circuit_is_not_called_optimal():
    qc = QuantumCircuit(3)
    qc.cx(0, 1)
    qc.cx(0, 1)
    qc.cx(1, 2)
    r = cxlower.lower_bound(qc)
    assert r['ok'] and r['all_to_all'] == 1 and not r['optimal_all'] and not r['optimal_line']


def test_optimal_line_needs_native_neighbour_gates():
    # AUD7 H1: SWAP counted as one gate, and non-adjacent CX, must not give optimal_line
    from qiskit import QuantumCircuit
    from qoptct.rot import cxlower as X
    a = QuantumCircuit(2); a.swap(0, 1); a.cx(0, 1)
    assert X.lower_bound(a)['optimal_line'] is False
    b = QuantumCircuit(3); b.cx(0, 2); b.cx(0, 1)
    r = X.lower_bound(b)
    assert r['optimal_line'] is False and r['optimal_all'] is True
    c = QuantumCircuit(3); c.cx(0, 1); c.cx(1, 2)
    assert X.lower_bound(c)['optimal_line'] is True
