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

HW3: :func:`rot_proof` gives a RIGOROUS label first (full-unitary comparison; routing ancillas supported up to ROT_MAX_K used qubits):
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
ROT_BUDGET = 20.0       # seconds for the rigorous proof attempt; if it does not finish the QCEC / numeric path runs
BASIS = ["u", "cx", "swap"]
QCEC_SEED = 20261207   # fixed seed of the QCEC simulation checker (0 would mean: new random stimuli on every call)



def _has_own_matrix(op):
    """True if Qiskit can give this gate a matrix without its definition (__array__ or an own to_matrix): Operator uses that matrix."""
    if hasattr(op, "__array__"):
        return True
    from qiskit.circuit import Gate
    return getattr(type(op), "to_matrix", Gate.to_matrix) is not Gate.to_matrix

def _unroll(circ):
    from qiskit import transpile
    return transpile(circ, basis_gates=BASIS, optimization_level=0)


def build_pair(logical, comp, init_map, final_map, sigma=None):
    """-> (reference, compiled, data_positions, k): both on k compact qubits (see module doc).  ``sigma`` (HW3, compact positions):
    where the content of every non-logical start position ends; default: an arbitrary pairing (enough for QCEC, which treats those
    positions as ancillas in |0>; a full-unitary comparison needs the true pairing, see :func:`ancilla_permutation`)."""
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
    rest_s = [p for p in range(k) if p not in src]
    if sigma is not None:
        tgt.update({p: sigma[p] for p in rest_s})
    else:
        tgt.update(zip(rest_s, [p for p in range(k) if p not in dst]))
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


ROT_MAX_K = 16          # largest number of used qubits for the full-unitary route with routing ancillas


def _apply(psi, mat, qs, k):
    import numpy as np
    t = psi.reshape((2,) * k)
    if len(qs) == 1:
        ax = k - 1 - qs[0]
        t = np.moveaxis(np.tensordot(mat, t, axes=([1], [ax])), 0, ax)
    else:
        a, b = (k - 1 - qs[0]), (k - 1 - qs[1])      # matrix index: qs[0] is the low bit
        m = mat.reshape(2, 2, 2, 2)                  # [out_b, out_a, in_b, in_a] with b = qs[1]
        t = np.moveaxis(np.tensordot(m, t, axes=([2, 3], [b, a])), [0, 1], [b, a])
    return t.reshape(-1)


def ancilla_permutation(comp_compact, src, dst, k):
    """Where does the content of every non-logical start position end?  Simulates the compact circuit on |e_p> (only position p in
    |1>, the logical qubits in |0>) and reads the single non-logical position whose marginal is |1>.  -> {p: q} (a bijection from the positions outside
    ``src`` onto the positions outside ``dst``) or None.  A GUESS used only to build the reference of the full-unitary proof; a wrong
    guess can only make that proof fail, never succeed."""
    import numpy as np
    rest_s = [p for p in range(k) if p not in src]
    mats = []
    for ins in comp_compact.data:
        op = ins.operation
        qs = [comp_compact.find_bit(q).index for q in ins.qubits]
        mats.append((np.asarray(op.to_matrix(), dtype=complex), qs))
    sigma = {}
    for p in rest_s:
        psi = np.zeros(2 ** k, dtype=complex)
        psi[1 << p] = 1.0
        for m, qs in mats:
            psi = _apply(psi, m, qs, k)
        pr = (np.abs(psi) ** 2).reshape((2,) * k)
        free = [q for q in range(k) if q not in dst]
        one = []
        for q in free:       # marginal probability of |1> at position q (the logical qubits are in superpositions, so no basis state)
            ax = k - 1 - q
            m1 = float(np.take(pr, 1, axis=ax).sum())
            if m1 > 1 - 1e-6:
                one.append(q)
            elif m1 > 1e-6:
                return None
        if len(one) != 1:
            return None
        sigma[p] = one[0]
    if sorted(sigma.values()) != sorted(p for p in range(k) if p not in dst):
        return None
    return sigma


def rot_proof(logical, comp, init_map, final_map, eps=ROT_EPS, budget=ROT_BUDGET, info=None, words=True):
    """HW3: rigorous end-to-end check by qoptct.rot.epsilon.check_texts, as FULL unitaries on the k used qubits:
    [logical on the start positions, then a swap network that carries logical qubit i to its final position and every other start
    position to the position where the compiled circuit puts its content] against [compiled].  Equality of the full unitaries
    (up to a global phase, operator distance <= eps by interval arithmetic, standard-reader discrepancy included) implies the claim of
    this module for ancillas in |0>.  Routing through unused qubits (k > n) is supported up to ``ROT_MAX_K`` used qubits: the pairing of the
    other positions is found by simulation (a guess; a wrong guess only leads to no proof).  -> ``proved-exact`` | ``proved-within-eps``
    | None (no proof: the caller falls back to QCEC / numbers).  Never answers "not equivalent"."""
    n = logical.num_qubits
    try:
        order, _ = _compact(comp, list(init_map), list(final_map))
        k = len(order)
        if k < n or k > ROT_MAX_K and k != n:
            return None
        from qiskit import qasm2
        from ..rot.epsilon import check_texts
        sigma = None
        if k > n:
            _, B0, src0, _ = build_pair(logical, comp, init_map, final_map)
            dst0 = [order.index(p) for p in final_map]
            sigma = ancilla_permutation(B0, src0, dst0, k)
            if sigma is None:
                return None
        A, B, src, k = build_pair(logical, comp, init_map, final_map, sigma=sigma)
        # U2 (HOLES U2-H1) / E6 (HOLES E6-H1): Qiskit's OpenQASM 2 exporter prints an angle within 1e-12 of a pi fraction as that
        # fraction, so the texts were not the circuits (2500 angles pi/4 + 9e-13 against pi/4: true distance 1.1e-9, answer
        # proved-within-eps 1e-9).  Both protections are kept:
        #   E6: no Qiskit translation at all (exact-class reading, ECR as a Clifford circuit, 1-qubit runs as Clifford+T words);
        #       the rigorous cost of those rewritings (``extra``) is taken out of eps before the symbolic check;
        #   U2: the texts are written by qoptct.easy.exact_text (every double digit for digit) and accepted only if Qiskit reads
        #       them back as the same instructions bit for bit; if a circuit cannot be written so there is no proof.
        from fractions import Fraction
        from .nativeproof import exact_texts
        ta, tb, extra = exact_texts(A, B, words=words, info=info)
        rest = Fraction(str(eps)) - extra
        if rest <= 0:
            return None
        rep = check_texts(ta, tb, rest, budget, 64)
        if info is not None:
            info["rot_status"] = rep.get("status")
            info["rot_why"] = str(rep.get("why"))[:300]
            info["rot_bound"] = (rep.get("bound") or {}).get("total_upper")
    except Exception as e:
        if info is not None:
            info["rot_error"] = "%s: %s" % (type(e).__name__, str(e)[:200])
        return None
    if rep.get("status") == "PROVED":
        return PROVED_EXACT if extra == 0 else PROVED_EPS
    if rep.get("status") == "PROVED-WITHIN-EPS":
        return PROVED_EPS
    return None


DENSE_WORK = 1 << 33    # default cost limit (gates * 2^(k+n)) of the dense rigorous proof inside verify_formal: well under a minute


def dense_label(logical, comp, init_map, final_map, eps=ROT_EPS, max_work=DENSE_WORK, info=None):
    """E6: ``proved-within-eps`` if :func:`qoptct.hw.dense.dense_proof` gives a rigorous bound <= eps (exact-class reading, ECR as the
    exact Clifford, explicit layout, a-priori rounding bound), else None.  Never a refutation."""
    try:
        from .dense import dense_proof
        if dense_proof(logical, comp, init_map, final_map, eps=eps, max_work=max_work, info=info) is True:
            return PROVED_EPS
    except Exception as e:       # anything unexpected: no answer, never a proof
        if info is not None:
            info["refused"] = "error: %s" % type(e).__name__
    return None


def _own_matrix_gate(circ, depth=0):
    """Name of the first gate (searched through definitions of plain gates) that carries its own matrix which may differ from its
    definition -- UnitaryGate, PauliEvolutionGate, library composites, user classes with __array__ -- else None.  Gates of
    qiskit.circuit.library.standard_gates and the OpenQASM 2 reader's defined gates (matrix computed from the definition) are fine."""
    try:
        from qiskit.qasm2.parse import _DefinedGate
    except Exception:
        _DefinedGate = None
    if depth > 64:
        return "nested too deep"
    for ins in circ.data:
        op = ins.operation
        mod = getattr(getattr(op, "base_class", type(op)), "__module__", "")
        if mod.startswith("qiskit.circuit.library.standard_gates") or op.name in ("measure", "barrier", "delay", "reset"):
            continue
        if _has_own_matrix(op) and type(op) is not _DefinedGate:
            return op.name
        d = getattr(op, "definition", None)
        if d is not None:
            r = _own_matrix_gate(d, depth + 1)
            if r:
                return r
    return None


def verify_formal(logical, comp, init_map, final_map, max_qubits=12, timeout=60.0, numeric_fallback=True,
                  max_numeric_qubits=24, rigorous=True, dense_work=DENSE_WORK, info=None):
    """-> (True | False | None, label).  See the module doc for the labels.  ``rigorous``: first the rigorous provers --
    E6 :func:`dense_label` (dense bound, at most ``dense_work`` element updates), E6 :func:`native_proof` (symbolic, exact reading of
    the native gates), HW3 :func:`rot_proof` -- with labels ``proved-within-eps`` / ``proved-exact``; if none has an answer the
    QCEC / numeric path below is used as before.  ``info`` (dict, optional) receives ``method`` and the numbers of the proof."""
    n = logical.num_qubits
    init_map, final_map = list(init_map), list(final_map)
    if len(init_map) != n or len(final_map) != n or len(set(init_map)) != n or len(set(final_map)) != n:
        return False, "refuted"
    order, _ = _compact(comp, init_map, final_map)
    verdict = None
    if info is None:
        info = {}
    if rigorous:
        bad = _own_matrix_gate(logical) or _own_matrix_gate(comp)
        if bad:                      # AUD8: such a gate's matrix (what Qiskit's Operator uses) can differ from its definition
            info["rigorous_refused"] = "gate with its own matrix: %s" % bad
            rigorous = False
    if rigorous:
        d = {}
        lab = dense_label(logical, comp, init_map, final_map, max_work=dense_work, info=d)
        info["dense"] = d
        if lab is not None:
            info["method"] = "dense"
            return True, lab
    if rigorous and len(order) <= max(n, ROT_MAX_K):
        ri = {}
        lab = rot_proof(logical, comp, init_map, final_map, info=ri)
        if lab is None and (ri.get("runs_rewritten") or ri.get("angles_tied")) and ri.get("rot_status") == "NOT_PROVED":
            ri2 = {}                 # the rewriting of 1-qubit runs is a heuristic: ask once more for the circuit as it is
            lab = rot_proof(logical, comp, init_map, final_map, info=ri2, words=False)
            if lab is not None:
                ri = ri2
        info["rot"] = ri
        if lab is not None:
            info["method"] = "rot"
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
