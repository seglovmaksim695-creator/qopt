"""Formal equivalence check of a compiled (laid out + routed) circuit against the logical circuit (<= 12 used qubits).

Claim that is proved (same as :func:`qoptct.hw.check.verify_compiled`, but by a decision-diagram / ZX equivalence
checker instead of random states):  for every state |psi> of the logical qubits placed on the physical qubits
``init_map`` (all other used physical qubits in |0>), the compiled circuit gives U|psi> on ``final_map`` and leaves
every other used qubit in |0>, up to a global phase.  Qubits that the compiled circuit never touches are idle in both.

Method: both circuits are compacted to the k used physical qubits and rewritten *exactly* to {u, cx, swap}
(ECR, CZ, SX, RZ, ... are expanded by Qiskit's unrolling, which is exact up to a global phase), so MQT QCEC knows every
gate (it answers ``no_information`` on ECR).  The reference circuit is the logical circuit on the ``init_map`` positions
followed by a swap network that carries logical qubit i to the position of ``final_map[i]``.  All positions outside
``init_map`` are marked *ancillary* in both circuits, so QCEC compares the circuits on the subspace where they start in
|0> and requires that the outputs agree there (ancillas are NOT garbage: they must return to |0>).

Labels (as in 0.9; only ``proved-*`` is a proof):
  ``proved-qcec``      QCEC answered ``equivalent`` or ``equivalent_up_to_global_phase`` (``probably_equivalent`` is a
                       sampling answer and is NOT accepted);
  ``refuted``          QCEC answered ``not_equivalent``;
  ``checked-numeric``  QCEC had no answer (or > ``max_qubits`` used qubits) and the numerical state-vector check passed;
  ``unverified``       nothing could be checked.
QCEC works with floating-point decision diagrams (tolerance ~1e-13), not with exact arithmetic: it is a formal
method for the circuit structure but not a symbolic proof like ``proved-exact`` of ``qoptct.verify``.
"""
from qiskit import QuantumCircuit

from .check import _compact, verify_compiled

PROVED = "proved-qcec"
BASIS = ["u", "cx", "swap"]


def _unroll(circ):
    from qiskit import transpile
    return transpile(circ, basis_gates=BASIS, optimization_level=0)


def build_pair(logical, comp, init_map, final_map):
    """-> (reference, compiled, data_positions, k): both on k compact qubits (see module doc)."""
    n = logical.num_qubits
    init_map, final_map = list(init_map), list(final_map)
    order, idx = _compact(comp, init_map, final_map)
    k = len(order)
    B = QuantumCircuit(k)
    for ins in comp.data:
        if ins.operation.name in ("barrier", "delay"):
            continue
        if ins.operation.name in ("measure", "reset") or ins.clbits:
            raise ValueError("verify_formal needs circuits without measurements")
        B.append(ins.operation, [idx[comp.find_bit(q).index] for q in ins.qubits])
    A = QuantumCircuit(k)
    src = [idx[p] for p in init_map]
    dst = [idx[p] for p in final_map]
    A.compose(logical, qubits=src, inplace=True)
    tgt = dict(zip(src, dst))
    tgt.update(zip([p for p in range(k) if p not in src], [p for p in range(k) if p not in dst]))
    cur = list(range(k))          # cur[pos] = original position whose content sits at pos
    where = list(range(k))        # where[orig] = current position
    for o in range(k):
        t, j = tgt[o], where[o]
        if j != t:
            A.swap(j, t)
            a, b = cur[j], cur[t]
            cur[j], cur[t] = b, a
            where[b], where[a] = j, t
    return A, B, src, k


def qcec_equivalence(A, B, src, k, timeout=60.0):
    """QCEC verdict string for the pair of :func:`build_pair`: 'equivalent' | 'not_equivalent' | other."""
    import mqt.core as mc
    from mqt import qcec
    a, b = mc.load(_unroll(A)), mc.load(_unroll(B))
    for q in range(k):
        if q not in src:
            a.set_circuit_qubit_ancillary(q)
            b.set_circuit_qubit_ancillary(q)
    r = qcec.verify(a, b, timeout=timeout)
    return str(r.equivalence).rsplit(".", 1)[-1]


def verify_formal(logical, comp, init_map, final_map, max_qubits=12, timeout=60.0, numeric_fallback=True,
                  max_numeric_qubits=26):
    """-> (True | False | None, label).  See the module doc for the labels."""
    n = logical.num_qubits
    init_map, final_map = list(init_map), list(final_map)
    if len(init_map) != n or len(final_map) != n or len(set(init_map)) != n or len(set(final_map)) != n:
        return False, "refuted"
    order, _ = _compact(comp, init_map, final_map)
    verdict = None
    if len(order) <= max_qubits:
        A, B, src, k = build_pair(logical, comp, init_map, final_map)
        try:
            verdict = qcec_equivalence(A, B, src, k, timeout)
        except Exception as e:  # QCEC missing or failing: fall back, never claim a proof
            verdict = "error:" + type(e).__name__
        if verdict in ("equivalent", "equivalent_up_to_global_phase"):
            return True, PROVED
        if verdict == "not_equivalent":
            # QCEC's floating-point decision diagrams can report a FALSE "not_equivalent" on long dense circuits with
            # arbitrary angles (seen in HW2 on randomcircuit_10: 4000 gates, answer depended on the qubit order).
            # So a refutation is final only when the numerical check agrees; if it says "equal" the circuit is NOT
            # called proved (the formal answer and the numerical one disagree) and gets the numeric label.
            if not numeric_fallback:
                return False, "refuted"
            try:
                rn = verify_compiled(logical, comp, init_map, final_map, max_qubits=max_numeric_qubits)
            except RuntimeError:
                rn = None
            if rn is True:
                return True, "checked-numeric"
            return False, "refuted"
    if not numeric_fallback:
        return None, "unverified"
    try:
        r = verify_compiled(logical, comp, init_map, final_map, max_qubits=max_numeric_qubits)
    except RuntimeError:  # e.g. more than 20 used qubits without qiskit-aer: cannot be checked, never "verified"
        r = None
    if r is True:
        return True, "checked-numeric"
    if r is False:
        return False, "refuted"
    return None, "unverified"


def is_proof(label):
    return label is not None and label.startswith("proved-")
