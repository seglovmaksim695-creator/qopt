# SPDX-License-Identifier: Apache-2.0
"""Numerical refutation for `qoptct check` (V12).  Only used when no proof was found; it can ONLY say REFUTED or
nothing (never "equal").

Both files are read by the STANDARD reader (Qiskit).  For a state psi let
    d(psi) = min_phi || U psi - e^{i phi} V psi ||        (computed directly, not through the overlap)
Because the operator distance D = min_phi || U - e^{i phi} V || satisfies D >= d(psi) for every unit vector psi,
a state with d(psi) > max(1e-6, eps) + 1e-9 proves that U and V differ by more than eps (up to a global phase)
-- as long as the floating point error of the simulation is far below the margin (n <= 20 qubits, double precision:
the error of d is ~1e-12 for the sizes used here; the margin is 1e-9).  The state is reported as the counterexample.
Not supported (answer: no conclusion): measurements, resets, classical control, free parameters, > 20 qubits.
"""
import time

import numpy as np

MARGIN = 1e-9
MIN_DIST = 1e-6
MAX_DENSE = 10
MAX_SV = 20


class NoConclusion(Exception):
    pass


def _unitary_circuit(text):
    from ..stdgate import qiskit_read
    from ..rot.qasm import _special_kind as _kind
    try:
        qc, _ = qiskit_read(text)
    except Exception as e:  # noqa: BLE001
        raise NoConclusion('the standard reader cannot read the file: %s: %s' % (type(e).__name__, str(e)[:150]))
    if qc.parameters:
        raise NoConclusion('free parameters')
    if qc.num_clbits or any(_kind(i.operation) in ('measure', 'reset') or getattr(i.operation, 'condition', None)
                            for i in qc.data):
        raise NoConclusion('measurements / resets / classical control')
    if any(_kind(i.operation) in ('barrier', 'delay') for i in qc.data):
        from qiskit import QuantumCircuit
        c2 = QuantumCircuit(*qc.qregs, global_phase=qc.global_phase)
        for i in qc.data:
            if _kind(i.operation) not in ('barrier', 'delay'):
                c2.append(i.operation, i.qubits, i.clbits)
        qc = c2
    return qc


def _dist(a, b):
    """min over phi of || a - e^{i phi} b ||  (a, b vectors or matrices' columns stacked as 1-D)."""
    c = np.vdot(b, a)
    ph = c / abs(c) if abs(c) > 1e-300 else 1.0
    return float(np.linalg.norm(a - ph * b))


def _random_product(n, rng):
    v = np.array([1.0 + 0j])
    angs = []
    for _ in range(n):
        th, ph = float(rng.uniform(0, np.pi)), float(rng.uniform(0, 2 * np.pi))
        q = np.array([np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)])
        v = np.kron(q, v)                    # qubit 0 = least significant (Qiskit order)
        angs.append((round(th, 6), round(ph, 6)))
    return v, angs


def _basis_name(idx, n):
    return ''.join(str((idx >> k) & 1) for k in range(n))      # q0 first


def refute(ref_text, out_text, eps, deadline, seed=0):
    """-> dict(refuted=bool, why, counterexample, distance, ...).  eps: float.  Raises nothing."""
    try:
        return _refute(ref_text, out_text, float(eps), deadline, seed)
    except NoConclusion as e:
        return dict(refuted=False, why=str(e))
    except Exception as e:  # noqa: BLE001
        return dict(refuted=False, why='refutation failed: %s: %s' % (type(e).__name__, str(e)[:150]))


def _refute(ref_text, out_text, eps, deadline, seed):
    from qiskit.quantum_info import Operator, Statevector
    a, b = _unitary_circuit(ref_text), _unitary_circuit(out_text)
    n = a.num_qubits
    if b.num_qubits != n:
        raise NoConclusion('different number of qubits (%d, %d)' % (n, b.num_qubits))
    if n > MAX_SV:
        raise NoConclusion('more than %d qubits' % MAX_SV)
    thr = max(MIN_DIST, eps) + MARGIN
    rng = np.random.default_rng(seed)
    best = (-1.0, None)
    if n <= MAX_DENSE:
        U, V = Operator(a).data, Operator(b).data
        for j in range(1 << n):
            d = _dist(U[:, j], V[:, j])
            if d > best[0]:
                best = (d, dict(kind='basis state', state=_basis_name(j, n), order='q0 first'))
        for k in range(6):
            v, angs = _random_product(n, rng)
            d = _dist(U @ v, V @ v)
            if d > best[0]:
                best = (d, dict(kind='product state', bloch_theta_phi_per_qubit=angs, order='q0 first'))
        for k in range(2):
            v = rng.normal(size=1 << n) + 1j * rng.normal(size=1 << n)
            v /= np.linalg.norm(v)
            d = _dist(U @ v, V @ v)
            if d > best[0]:
                best = (d, dict(kind='random vector', seed=seed, index=k))
    else:
        tests = [('basis', 0), ('prod', 1), ('prod', 2), ('basis', int(rng.integers(1, 1 << n)))]
        for kind, arg in tests:
            if time.time() > deadline:
                raise NoConclusion('time limit of the refutation reached')
            if kind == 'basis':
                v = np.zeros(1 << n, complex)
                v[arg] = 1
                desc = dict(kind='basis state', state=_basis_name(arg, n), order='q0 first')
            else:
                v, angs = _random_product(n, rng)
                desc = dict(kind='product state', bloch_theta_phi_per_qubit=angs, order='q0 first')
            outs = []
            for qc in (a, b):
                sv = Statevector(v.copy())
                for inst in qc.data:
                    if time.time() > deadline:
                        raise NoConclusion('time limit of the refutation reached')
                    sv = sv.evolve(inst.operation, [qc.find_bit(q).index for q in inst.qubits])
                outs.append(np.asarray(sv.data))
            d = _dist(outs[0], outs[1])
            if d > best[0]:
                best = (d, desc)
            if best[0] > thr + 0.01:
                break
    d, desc = best
    if d > thr:
        return dict(refuted=True, distance=d, counterexample=desc, threshold=thr,
                    why='the standard reader gives different results (up to a global phase) on the state: '
                        'distance %.3g > %.3g' % (d, thr))
    return dict(refuted=False, max_state_distance=d,
                why='no distinguishing state found (largest state distance %.3g, needed > %.3g)' % (d, thr))
