"""pytest tests/test_hw_formal.py -- formal (QCEC) equivalence check with layout and output permutation, labels,
fast mode (work budget, reproducibility), verification policy of compile_hw (no unverified result)."""
import pytest
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import CouplingMap

pytest.importorskip("mqt.qcec")

from qoptct.hw import formal as F
from qoptct.hw.check import maps_from_transpiled
from qoptct.hw.compiler import HwUnverified, compile_hw, valid_for
from qoptct.hw.device import Device


def _routed(qc, basis, n_phys=4, layout=None):
    cm = CouplingMap.from_line(n_phys)
    tc = transpile(qc, coupling_map=cm, basis_gates=basis, initial_layout=layout, optimization_level=1, seed_transpiler=3)
    init, fin = maps_from_transpiled(tc, qc.num_qubits)
    return tc.remove_final_measurements(inplace=False), init, fin


def _ghz_ish():
    qc = QuantumCircuit(3)
    qc.h(0); qc.cx(0, 1); qc.t(1); qc.cx(1, 2); qc.cx(0, 2); qc.s(2)
    return qc


@pytest.mark.parametrize("basis", [["ecr", "rz", "sx", "x"], ["cz", "rz", "sx", "x"], ["cx", "rz", "sx", "x"]])
def test_formal_native_bases(basis):
    """ECR / CZ / CX native circuits with a non-trivial layout (routing through unused qubits, output permutation)."""
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, basis, 5, layout=[0, 2, 4])
    ok, label = F.verify_formal(qc, tc, init, fin)
    assert ok is True and label == "checked-qcec" and not F.is_proof(label)


def test_formal_refutes_mutation_and_wrong_maps():
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["ecr", "rz", "sx", "x"], 5, layout=[0, 2, 4])
    bad = tc.copy()
    bad.x(fin[0])
    assert F.verify_formal(qc, bad, init, fin)[0] is False
    wrong = list(fin)
    wrong[0], wrong[1] = wrong[1], wrong[0]
    ok, label = F.verify_formal(qc, tc, init, wrong)
    assert ok is False and label == "refuted"
    assert F.verify_formal(qc, tc, init[:2], fin)[0] is False


def test_qcec_false_refutation_is_cross_checked(monkeypatch):
    """QCEC said not_equivalent on a valid circuit in HW2 (floating-point DD): the numerical check decides, and the result is no proof."""
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 4)
    monkeypatch.setattr(F, "qcec_equivalence", lambda *a, **k: "not_equivalent")
    # FIX5: the two checks disagree -> "unverified" (not handed out without allow_unverified)
    assert F.verify_formal(qc, tc, init, fin) == (None, "unverified")
    bad = tc.copy()
    bad.x(fin[0])
    assert F.verify_formal(qc, bad, init, fin) == (False, "refuted")
    assert F.verify_formal(qc, tc, init, fin, numeric_fallback=False) == (False, "refuted")


def test_numeric_fallback_without_simulator_is_unverified_not_an_error(monkeypatch):
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 4)

    def boom(*a, **k):
        raise RuntimeError("install qiskit-aer to verify circuits on more than 20 used qubits")
    monkeypatch.setattr(F, "verify_compiled", boom)
    assert F.verify_formal(qc, tc, init, fin, max_qubits=2) == (None, "unverified")


def test_formal_ancilla_must_return_to_zero_but_may_be_a_control():
    qc = QuantumCircuit(2)
    qc.h(0); qc.cx(0, 1)
    comp = QuantumCircuit(3)
    comp.h(0); comp.cx(0, 2)           # logical 0 -> qubit 0, logical 1 -> qubit 2; qubit 1 is an ancilla
    assert F.verify_formal(qc, comp, [0, 2], [0, 2]) == (True, "checked-qcec")
    dirty = comp.copy()
    dirty.cx(0, 1)                      # leaves the ancilla entangled with the data: not the logical circuit
    assert F.verify_formal(qc, dirty, [0, 2], [0, 2])[0] is False
    ctrl = QuantumCircuit(3)
    ctrl.cx(1, 2)                       # controlled by an ancilla in |0>: the identity on the allowed inputs
    ctrl.compose(comp, inplace=True)
    # U1: this case used to be flaky (QCEC's simulation checker sometimes won the race and said "not_equivalent" for this
    # CORRECT circuit: 29/40 checked-qcec, 11/40 unverified in the coordinator's measurement).  It is deterministic now:
    # a fixed seed, and a "not_equivalent" is re-asked of the exact alternating checker.  The requirement for WRONG
    # circuits is unchanged and is repeated here: always refuted.
    for _ in range(12):
        assert F.verify_formal(qc, ctrl, [0, 2], [0, 2]) == (True, "checked-qcec")
        assert F.verify_formal(qc, dirty, [0, 2], [0, 2]) == (False, "refuted")
    # the output permutation: the same circuit followed by a swap, with the maps saying so
    sw = comp.copy()
    sw.swap(0, 2)
    assert F.verify_formal(qc, sw, [0, 2], [2, 0]) == (True, "checked-qcec")
    assert F.verify_formal(qc, sw, [0, 2], [0, 2])[0] is False


def test_no_information_is_never_a_proof(monkeypatch):
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 4)
    monkeypatch.setattr(F, "qcec_equivalence", lambda *a, **k: "no_information")
    assert F.verify_formal(qc, tc, init, fin) == (True, "checked-numeric")
    monkeypatch.setattr(F, "qcec_equivalence", lambda *a, **k: "probably_equivalent")
    assert F.verify_formal(qc, tc, init, fin) == (True, "checked-numeric")
    assert F.verify_formal(qc, tc, init, fin, numeric_fallback=False) == (None, "unverified")
    # above the qubit limit of the formal check the numerical check is used
    monkeypatch.undo()
    assert F.verify_formal(qc, tc, init, fin, max_qubits=2) == (True, "checked-numeric")
    assert F.verify_formal(qc, tc, init, fin, max_qubits=2, max_numeric_qubits=2) == (None, "unverified")


# ---- compile_hw: policy and fast mode ----------------------------------------------------------------------------
@pytest.fixture(scope="module")
def hh():
    return Device("heavyhex:3")


def test_compile_hw_labels_and_fast_default(hh):
    qc = _ghz_ish()
    r = compile_hw(qc, hh, strategies=["qiskit", "hw"])
    assert r.mode == "fast" and r.verified is True and r.verification == "checked-qcec"
    assert valid_for(r.circuit, hh) and r.reproducible


def test_fast_mode_is_reproducible(hh):
    qc = _ghz_ish()
    a = compile_hw(qc, hh, strategies=["qiskit", "hw"])
    b = compile_hw(qc, hh, strategies=["qiskit", "hw"])
    assert a.reproducible and b.reproducible
    assert a.strategy == b.strategy and a.init_map == b.init_map and a.final_map == b.final_map
    assert a.circuit == b.circuit


def test_wall_clock_stop_marks_result_not_reproducible(hh, monkeypatch):
    from qoptct.hw import compiler as C
    monkeypatch.setattr(C, "WORK_CAP_FACTOR", 0.0)
    monkeypatch.setattr(C, "WALL_SLACK", -1.0)   # the emergency cap fires at once
    r = compile_hw(_ghz_ish(), hh, strategies=["qiskit", "hw"])
    assert r.reproducible is False and r.verified is True


def test_explicit_budget_overrides_fast(hh):
    r = compile_hw(_ghz_ish(), hh, strategies=["qiskit", "hw"], trials=8, seeds=(0,))
    assert r.reproducible is False and r.verified is True


def test_refuted_candidate_is_never_returned(hh, monkeypatch):
    from qoptct.hw import compiler as C
    real = C.verify_formal
    calls = []

    def liar(logical, comp, init, fin, **k):   # the first (best) candidate is reported as refuted
        calls.append(1)
        return (False, "refuted") if len(calls) == 1 else real(logical, comp, init, fin, **k)
    monkeypatch.setattr(C, "verify_formal", liar)
    r = compile_hw(_ghz_ish(), hh, strategies=["qiskit", "hw"])
    assert r.refuted and r.verified is True and r.strategy not in r.refuted


def test_nothing_verified_means_no_result_unless_allowed(hh, monkeypatch):
    from qoptct.hw import compiler as C
    monkeypatch.setattr(C, "verify_formal", lambda *a, **k: (None, "unverified"))
    with pytest.raises(HwUnverified):
        compile_hw(_ghz_ish(), hh, strategies=["qiskit", "hw"])
    r = compile_hw(_ghz_ish(), hh, strategies=["qiskit"], allow_unverified=True)
    assert r.verification == "unverified" and r.verified is None


def test_require_proof(hh, monkeypatch):
    from qoptct.hw import compiler as C
    monkeypatch.setattr(C, "verify_formal", lambda *a, **k: (True, "checked-numeric"))
    with pytest.raises(HwUnverified):
        compile_hw(_ghz_ish(), hh, strategies=["qiskit"], require_proof=True)
    assert compile_hw(_ghz_ish(), hh, strategies=["qiskit"]).verification == "checked-numeric"


def test_cli_deep_flag_and_labels(tmp_path, capsys):
    from qiskit import qasm2
    from qoptct.hw.cli import main_hw
    src = tmp_path / "in.qasm"
    src.write_text(qasm2.dumps(_ghz_ish()))
    rc = main_hw([str(src), "--backend", "heavyhex:3", "-o", str(tmp_path / "o.qasm"), "--strategies", "qiskit,hw",
                  "--require-qcec"])
    out = capsys.readouterr().out
    assert rc == 0 and "verification: checked-qcec" in out and "mode: fast" in out


def test_require_proof_rejects_qcec_label_but_require_qcec_accepts(hh):
    """FIX5 (AUD5 H2): checked-qcec is not an exact proof; --require-proof never accepts it."""
    with pytest.raises(HwUnverified):
        compile_hw(_ghz_ish(), hh, strategies=["qiskit"], require_proof=True)
    r = compile_hw(_ghz_ish(), hh, strategies=["qiskit"], require_qcec=True)
    assert r.verification == "checked-qcec"


def test_cli_require_proof_exit_3(tmp_path, capsys):
    from qiskit import qasm2
    from qoptct.hw.cli import main_hw
    src = tmp_path / "in.qasm"
    src.write_text(qasm2.dumps(_ghz_ish()))
    rc = main_hw([str(src), "--backend", "heavyhex:3", "-o", str(tmp_path / "o.qasm"), "--strategies", "qiskit",
                  "--require-proof"])
    assert rc == 3 and not (tmp_path / "o.qasm").exists()


def test_numeric_check_is_strict():
    """FIX5: 1 - |<a|b>| <= 1e-12: an extra rz(1e-4) (infidelity ~2.5e-9) is refuted; the old test (1e-6) let it pass."""
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 4)
    assert F.verify_formal(qc, tc, init, fin, max_qubits=0) == (True, "checked-numeric")
    bad = tc.copy()
    bad.rz(1e-4, fin[0])
    assert F.verify_formal(qc, bad, init, fin, max_qubits=0) == (False, "refuted")
    bad2 = tc.copy()
    bad2.rz(1e-3, fin[1])
    assert F.verify_formal(qc, bad2, init, fin, max_qubits=0) == (False, "refuted")


def test_qcec_tolerance_is_not_a_proof():
    """FIX5: QCEC accepts tiny deviations (AUD5: one extra rz(1e-8)); such a result may only be labelled checked-qcec."""
    qc = _ghz_ish()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 4)
    bad = tc.copy()
    bad.rz(1e-9, fin[0])
    ok, label = F.verify_formal(qc, bad, init, fin)
    assert not F.is_proof(label) and label in ("checked-qcec", "refuted", "unverified")
