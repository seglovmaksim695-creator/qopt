"""pytest tests/test_hw3.py -- HW3: rigorous end-to-end label (rot_proof), native rebuild, balanced objective, noisy simulation."""
import pytest
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import CouplingMap

pytest.importorskip("mqt.qcec")

from qoptct.hw import formal as F
from qoptct.hw.check import maps_from_transpiled
from qoptct.hw.compiler import best_logical, compile_hw, valid_for
from qoptct.hw.device import Device
from qoptct.hw.metrics import analyze
from qoptct.hw.native import rebuild_native, rebuild_routed


def _routed(qc, basis, n_phys, layout=None):
    tc = transpile(qc, coupling_map=CouplingMap.from_line(n_phys), basis_gates=basis, initial_layout=layout,
                   optimization_level=1, seed_transpiler=3)
    init, fin = maps_from_transpiled(tc, qc.num_qubits)
    return tc.remove_final_measurements(inplace=False), init, fin


def _logical():
    qc = QuantumCircuit(3)
    qc.h(0); qc.cx(0, 1); qc.t(1); qc.cx(1, 2); qc.rz(0.37, 2); qc.cx(0, 2); qc.s(2)
    return qc


@pytest.mark.parametrize("basis", [["cz", "rz", "sx", "x"], ["cx", "rz", "sx", "x"], ["ecr", "rz", "sx", "x"]])
def test_rot_proof_without_ancilla_is_rigorous(basis):
    qc = _logical()
    tc, init, fin = _routed(qc, basis, 3)
    assert len(set(init) | set(fin)) == 3
    ok, label = F.verify_formal(qc, tc, init, fin)
    assert ok is True and label in ("proved-within-eps", "proved-exact") and F.is_proof(label)


def test_rot_proof_rejects_damage():
    qc = _logical()
    tc, init, fin = _routed(qc, ["cz", "rz", "sx", "x"], 3)
    bad = tc.copy(); bad.rz(0.3, fin[0])
    assert F.rot_proof(qc, bad, init, fin) is None
    ok, label = F.verify_formal(qc, bad, init, fin)
    assert ok is not True and not label.startswith(("proved", "checked"))
    wrong = list(fin); wrong[0], wrong[1] = wrong[1], wrong[0]
    assert F.rot_proof(qc, tc, init, wrong) is None
    assert F.verify_formal(qc, tc, init, wrong)[0] is False
    wl = list(init); wl[0], wl[1] = wl[1], wl[0]
    assert F.rot_proof(qc, tc, wl, fin) is None


def test_rot_proof_with_routing_ancilla_and_flag_off():
    qc = _logical()
    tc, init, fin = _routed(qc, ["cz", "rz", "sx", "x"], 5, layout=[0, 2, 4])
    used = set(init) | set(fin) | {tc.find_bit(x).index for i in tc.data for x in i.qubits}
    assert F.rot_proof(qc, tc, init, fin) in ("proved-within-eps", "proved-exact", None)   # with extra qubits: full-unitary route or no answer
    if len(used) != 3:
        assert F.verify_formal(qc, tc, init, fin, rigorous=False) == (True, "checked-qcec")
    tc3, i3, f3 = _routed(qc, ["cz", "rz", "sx", "x"], 3)
    assert F.verify_formal(qc, tc3, i3, f3, rigorous=False) == (True, "checked-qcec")


def test_rot_proof_tiny_shift_vs_eps():
    """A real rotation of 1e-10 is within eps = 1e-9 (a true statement, either proved or no answer); 1e-3 is never proved."""
    qc = _logical()
    tc, init, fin = _routed(qc, ["cx", "rz", "sx", "x"], 3)
    small = tc.copy(); small.rz(1e-10, fin[0])
    assert F.rot_proof(qc, small, init, fin) in ("proved-within-eps", None)
    big = tc.copy(); big.rz(1e-3, fin[0])
    assert F.rot_proof(qc, big, init, fin) is None


def _redundant():
    qc = QuantumCircuit(3)
    qc.h(0); qc.cx(0, 1); qc.rz(0.8, 1); qc.cx(0, 1); qc.cx(1, 2); qc.cx(0, 1); qc.cx(0, 1); qc.cx(1, 2)
    qc.h(2)
    return qc


def test_native_rebuild_improves_and_is_valid():
    dev = Device("line:4")
    qc = _redundant()
    tc = transpile(qc, dev.backend, optimization_level=0, initial_layout=[0, 1, 2], seed_transpiler=1)
    init, fin = maps_from_transpiled(tc, 3)
    new, info = rebuild_native(tc, dev, init, fin, "fid")
    assert new is not None, info
    assert valid_for(new, dev)
    m0, m1 = analyze(tc, dev, fin), analyze(new, dev, fin)
    assert m1["twoq"] < m0["twoq"] and m1["fid"] >= m0["fid"]
    ok, label = F.verify_formal(qc, new, init, fin)
    assert ok is True and label in ("proved-within-eps", "proved-exact", "checked-qcec")


def test_native_rebuild_result_is_valid_strictly_better_or_none():
    dev = Device("line:3")
    qc = QuantumCircuit(2); qc.h(0); qc.cx(0, 1)
    tc = transpile(qc, dev.backend, optimization_level=3, initial_layout=[0, 1], seed_transpiler=1)
    init, fin = maps_from_transpiled(tc, 2)
    new, info = rebuild_native(tc, dev, init, fin, "fid")
    if new is None:
        assert info["status"] in ("no-change", "not-better")
        return
    m0, m1 = analyze(tc, dev, fin), analyze(new, dev, fin)
    assert valid_for(new, dev) and (m1["fid"], -m1["twoq"]) > (m0["fid"], -m0["twoq"])
    assert F.verify_formal(qc, new, init, fin)[0] is True


def test_rebuild_routed_keeps_semantics():
    dev = Device("line:4")
    raw = QuantumCircuit(4)
    raw.h(0); raw.cx(0, 1); raw.swap(1, 2); raw.cx(2, 3); raw.cx(2, 3); raw.swap(1, 2)
    new, info = rebuild_routed(raw, dev, [0, 1, 2, 3], [0, 1, 2, 3])
    assert new is not None and Operator(new).equiv(Operator(raw))


def test_compile_hw_balanced_and_no_rebuild():
    dev = Device("line:4")
    qc = _redundant()
    r1 = compile_hw(qc, dev, objective="balanced", mode="fast", rebuild=True)
    r0 = compile_hw(qc, dev, objective="balanced", mode="fast", rebuild=False)
    assert r1.verified is True and r0.verified is True
    assert not any(c.name.endswith("+blk") for c in r0.candidates)
    assert r1.metrics["twoq"] + r1.metrics["depth2q"] <= r0.metrics["twoq"] + r0.metrics["depth2q"]


def test_best_logical_is_none_or_equivalent():
    qc = _redundant()
    b = best_logical(qc, 20.0)
    assert b is None or Operator(b).equiv(Operator(qc))


def test_noisesim_basic():
    pytest.importorskip("qiskit_aer")
    from qoptct.hw import noisesim
    dev = Device("line:4")
    qc = _redundant()
    tc = transpile(qc, dev.backend, optimization_level=0, initial_layout=[0, 1, 2], seed_transpiler=1)
    init, fin = maps_from_transpiled(tc, 3)
    s = noisesim.simulate(qc, tc, dev, init, fin, n_random=1)
    assert 0.0 < s["state_fid_mean"] <= 1.0 + 1e-9 and 0.0 <= s["tvd"] <= 1.0 and 0.0 < s["hellinger"] <= 1.0 + 1e-9
    new, _ = rebuild_native(tc, dev, init, fin, "fid")
    assert new is not None
    s2 = noisesim.simulate(qc, new, dev, init, fin, n_random=1)
    assert s2["state_fid_mean"] >= s["state_fid_mean"] - 1e-6        # fewer noisy gates: not worse
    assert noisesim.simulate(qc, tc, dev, init, fin, max_qubits=2) is None


def test_noisesim_sees_a_wrong_circuit():
    pytest.importorskip("qiskit_aer")
    from qoptct.hw import noisesim
    dev = Device("line:4")
    qc = _logical()
    tc, init, fin = _routed(qc, ["cz", "rz", "sx", "x"], 4)
    good = noisesim.simulate(qc, tc, dev, init, fin, n_random=0)
    bad = tc.copy(); bad.x(fin[0])
    s = noisesim.simulate(qc, bad, dev, init, fin, n_random=0)
    assert s["state_fid_basis"] < good["state_fid_basis"] - 0.05


def test_ancilla_permutation_and_full_unitary_proof_with_routing_ancilla():
    """Logical qubits on 0 and 2 of a line of 3; the CX is routed through the unused middle qubit by SWAPs (content of 1 moves away and back)."""
    qc = QuantumCircuit(2)
    qc.rx(0.7, 0); qc.cx(0, 1); qc.rz(0.3, 1); qc.cx(1, 0)
    comp = QuantumCircuit(3)
    comp.rx(0.7, 0)
    comp.swap(0, 1); comp.cx(1, 2); comp.swap(0, 1)       # cx(0, 2) through the middle qubit
    comp.rz(0.3, 2)
    comp.swap(2, 1); comp.cx(1, 0); comp.swap(2, 1)       # cx(2, 0) through the middle qubit
    comp = transpile(comp, basis_gates=["cz", "rz", "sx", "x"], optimization_level=0)
    init, fin = [0, 2], [0, 2]
    assert F.rot_proof(qc, comp, init, fin) in ("proved-within-eps", "proved-exact")
    ok, label = F.verify_formal(qc, comp, init, fin)
    assert ok is True and F.is_proof(label)
    # the same circuit with a dirty ancilla and with a wrong layout is never proved
    bad = comp.copy(); bad.x(1)
    assert F.rot_proof(qc, bad, init, fin) is None and F.verify_formal(qc, bad, init, fin)[0] is False
    assert F.rot_proof(qc, comp, [2, 0], fin) is None
    from qoptct.hw.check import _compact
    order, _ = _compact(comp, init, fin)
    _, B, src, k = F.build_pair(qc, comp, init, fin)
    sig = F.ancilla_permutation(B, src, [order.index(p) for p in fin], k)
    assert sig == {1: 1}


def test_compile_hw_default_gives_rigorous_label_and_require_proof_works():
    from qiskit import qasm2
    hh = Device("heavyhex:3")
    qc = _logical()
    r = compile_hw(qc, hh, strategies=["qiskit", "hw"], require_proof=True)
    assert r.verified is True and F.is_proof(r.verification)
    r2 = compile_hw(qc, hh, strategies=["qiskit", "hw"], rigorous=False)
    assert r2.verification == "checked-qcec"


def test_cli_require_proof_and_no_rot_proof(tmp_path, capsys):
    from qiskit import qasm2
    from qoptct.hw.cli import main_hw
    src = tmp_path / "in.qasm"
    src.write_text(qasm2.dumps(_logical()))
    base = [str(src), "--backend", "heavyhex:3", "-o", str(tmp_path / "o.qasm"), "--strategies", "qiskit,hw", "--require-proof"]
    assert main_hw(base) == 0 and "proved-within-eps" in capsys.readouterr().out
    (tmp_path / "o.qasm").unlink()
    assert main_hw(base + ["--no-rot-proof"]) == 3 and not (tmp_path / "o.qasm").exists()
