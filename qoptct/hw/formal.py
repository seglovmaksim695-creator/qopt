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

HW3: when the compiled circuit uses exactly the n logical qubits (no routing ancilla), :func:`rot_proof` gives a RIGOROUS label first:
``proved-within-eps`` (qoptct.rot.epsilon: operator-norm distance <= 1e-9 up to a global phase, interval arithmetic) -- the only
labels of this module that are proofs; all others below are not.

Labels (FIX5, after audit AUD5 H2: NO QCEC / numeric label of this module is a proof; ``proved-*`` is reserved for the exact provers
of qoptct.verify / qoptct.dyadic, which do not read arbitrary-angle hardware circuits):
  ``checked-qcec``     QCEC answered ``equivalent`` or ``equivalent_up_to_global_phase`` (``probably_equivalent`` is a
                       sampling answer and is NOT accepted).  QCEC computes with floating-point decision diagrams and
                       a tolerance: it answered "equivalent" for circuits whose true distance was up to ~4e-8 (one extra
                       rz(1e-8); 24000 nearly cancelling rotations).  NOT a proof;
  ``refuted``          QCEC answered ``not_equivalent`` and the numerical check agrees;
  ``checked-numeric``  QCEC had no answer (or > ``max_qubits`` used qubits) and the numerical state-vector check passed
                       (1 - |<a|b>| <= NUMERIC_INFIDELITY on NUMERIC_TRIALS random product states);
  ``unverified``       nothing could be checked, OR QCEC said ``not_equivalent`` while the numerical check passed (the
                       two checks disagree: never handed out without ``allow_unverified``).
"""
from qiskit import QuantumCircuit
from ..rot.qasm import _special_kind as _kind, std_name as _std

from .check import _compact, verify_compiled

CHECKED_QCEC = "checked-qcec"
PROVED_EPS = "proved-within-eps"   # HW3: rigorous bound from qoptct.rot.epsilon.check_texts (only without extra qubits)
PROVED_EXACT = "proved-exact"
ROT_EPS = "1e-9"
ROT_BUDGET = 60.0
BASIS = ["u", "cx", "swap"]
QCEC_SEED = 20261207   # fixed seed of the QCEC simulation checker (0 would mean: new random stimuli on every call)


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
        if _kind(ins.operation) in ("barrier", "delay"):
            continue
        if _kind(ins.operation) in ("measure", "reset") or ins.clbits:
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


def qcec_equivalence(A, B, src, k, timeout=60.0, method="auto"):
    """QCEC verdict string for the pair of :func:`build_pair`: 'equivalent' | 'not_equivalent' | other.

    ``method="auto"`` is QCEC's default portfolio (checkers race in parallel threads; the simulation checker draws random
    stimuli, here from the fixed seed ``QCEC_SEED``).  ``method="alternating"`` is the exact decision-diagram checker alone
    (no random stimuli, no race): the same answer on every call.
    """
    import mqt.core as mc
    from mqt import qcec
    a, b = mc.load(_unroll(A)), mc.load(_unroll(B))
    for q in range(k):
        if q not in src:
            a.set_circuit_qubit_ancillary(q)
            b.set_circuit_qubit_ancillary(q)
    r = qcec.verify(a, b, timeout=timeout, seed=QCEC_SEED, method=method)
    return str(r.equivalence).rsplit(".", 1)[-1]


def rot_proof(logical, comp, init_map, final_map, eps=ROT_EPS, budget=ROT_BUDGET):
    """HW3: rigorous end-to-end check by qoptct.rot.epsilon.check_texts.  Only when the compiled circuit uses exactly the n qubits of
    the logical circuit (no routing ancillas: the circuits are then compared as full unitaries, the swap network of the output
    permutation is appended to the logical side).  -> ``proved-exact`` | ``proved-within-eps`` (operator distance <= eps up to a
    global phase, interval arithmetic, standard-reader discrepancy included) | None (no proof: caller falls back to QCEC / numbers).
    Never answers "not equivalent"."""
    n = logical.num_qubits
    try:
        order, _ = _compact(comp, list(init_map), list(final_map))
        if len(order) != n:
            return None
        from qiskit import qasm2
        from ..rot.epsilon import check_texts
        A, B, src, k = build_pair(logical, comp, init_map, final_map)
        rep = check_texts(qasm2.dumps(_unroll(A)), qasm2.dumps(_unroll(B)), eps, budget, 64)
    except Exception:
        return None
    if rep.get("status") == "PROVED":
        return PROVED_EXACT
    if rep.get("status") == "PROVED-WITHIN-EPS":
        return PROVED_EPS
    return None


def verify_formal(logical, comp, init_map, final_map, max_qubits=12, timeout=60.0, numeric_fallback=True,
                  max_numeric_qubits=24, rigorous=True):
    """-> (True | False | None, label).  See the module doc for the labels.  ``rigorous`` (HW3): first try :func:`rot_proof`
    (labels ``proved-within-eps`` / ``proved-exact``); if it has no answer the QCEC / numeric path below is used as before."""
    n = logical.num_qubits
    init_map, final_map = list(init_map), list(final_map)
    if len(init_map) != n or len(final_map) != n or len(set(init_map)) != n or len(set(final_map)) != n:
        return False, "refuted"
    order, _ = _compact(comp, init_map, final_map)
    verdict = None
    if rigorous and len(order) == n:
        lab = rot_proof(logical, comp, init_map, final_map)
        if lab is not None:
            return True, lab
    if len(order) <= max_qubits:
        A, B, src, k = build_pair(logical, comp, init_map, final_map)
        try:
            verdict = qcec_equivalence(A, B, src, k, timeout)
        except Exception as e:  # QCEC missing or failing: fall back, never claim a proof
            verdict = "error:" + type(e).__name__
        if verdict == "not_equivalent" and numeric_fallback:
            # FLAKY-test fix (U1): in the default portfolio the simulation checker can win the race and say "not_equivalent"
            # for a CORRECT circuit (seen: an ancilla used as a control; with the fixed seed it says so on every call, it
            # does not respect the ancilla constraint).  A "not_equivalent" is therefore asked once more of the exact
            # alternating checker alone, which gives the same answer on every call.  If it says "equivalent", the
            # numerical check must still pass (so a wrong circuit stays refuted); if it has no answer, the first verdict stands.
            try:
                v2 = qcec_equivalence(A, B, src, k, timeout, method="alternating")
            except Exception as e:
                v2 = "error:" + type(e).__name__
            if v2 in ("equivalent", "equivalent_up_to_global_phase"):
                try:
                    rn2 = verify_compiled(logical, comp, init_map, final_map, max_qubits=max_numeric_qubits)
                except RuntimeError:
                    rn2 = None
                if rn2 is True:
                    return True, CHECKED_QCEC
                if rn2 is False:
                    return False, "refuted"
                return None, "unverified"
        if verdict in ("equivalent", "equivalent_up_to_global_phase"):
            return True, CHECKED_QCEC
        if verdict == "not_equivalent":
            # QCEC's floating-point decision diagrams can report a FALSE "not_equivalent" on long dense circuits with
            # arbitrary angles (seen in HW2 on randomcircuit_10: 4000 gates, answer depended on the qubit order).
            # So a refutation is final only when the numerical check agrees; if it says "equal" the two checks
            # disagree and the candidate is "unverified" (FIX5; it was labelled checked-numeric before).
            if not numeric_fallback:
                return False, "refuted"
            try:
                rn = verify_compiled(logical, comp, init_map, final_map, max_qubits=max_numeric_qubits)
            except RuntimeError:
                rn = None
            if rn is True:
                return None, "unverified"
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
    """True only for a rigorous proof label (proved-*): ``proved-within-eps`` / ``proved-exact`` of :func:`rot_proof` (HW3).
    The QCEC and numeric labels of this module are never proofs (FIX5)."""
    return label is not None and label.startswith("proved-")


def is_qcec_checked(label):
    return label == CHECKED_QCEC
