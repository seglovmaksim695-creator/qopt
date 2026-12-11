"""FIX9: the two holes of audit AUD9 in the published 0.11.0.

H1: `qoptct.optimize(QuantumCircuit)` (both routes, QoptEasyPass, pass_manager, the init plugin) and `qoptct optimize FILE --target`
    replaced a gate that carries its own matrix (UnitaryGate, PauliEvolutionGate, `pow(x) @ gate` of OpenQASM 3, a class with
    __array__ / to_matrix) by its definition BEFORE the provers: PROVED / PROVED-WITHIN-EPS at a true distance up to 0.43.
H2: the FILE written by `qoptct optimize --target -o` and `qoptct hw -o` came from qiskit.qasm3.dumps, which rounds angles within
    1e-9 of a fraction of pi: 8 angles pi/4 + 9e-10 -> the file was 3.6e-9 away under the label "proved within 1e-9".
"""
import json
import math
import pathlib
import struct
import subprocess
import sys

import numpy as np
import pytest
from qiskit import QuantumCircuit, qasm3
from qiskit.circuit import Gate
from qiskit.circuit.library import CXGate, ECRGate, PauliEvolutionGate, UnitaryGate
from qiskit.quantum_info import Operator, SparsePauliOp

from qoptct import easy
from qoptct.easy import EasyError, optimize
from qoptct.hw.exactfile import ExactFileError, exact_qasm3, same_circuit
from qoptct.hw.formal import own_matrix_gate, rot_proof, verify_formal
from qoptct.rot.circuit import Unsupported
from qoptct.rot.qasm import expand_custom

ROOT = pathlib.Path(__file__).resolve().parents[1]
POW3 = ('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\nh q[0];\ncx q[0], q[1];\npow(0.9999999) @ swap q[0], q[2];\n'
        'rz(0.7) q[2];\ncx q[1], q[2];\n')


def run(*args):
    code = 'import sys; from qoptct.qopt_core import main; sys.argv[0] = "qoptct"; main()'
    return subprocess.run([sys.executable, '-c', code, *map(str, args)], capture_output=True, text=True, cwd=str(ROOT),
                          timeout=900)


# ------------------------------------------------------------------------------------------------ H1: the circuits of AUD9
def _near_cx():
    rng = np.random.default_rng(7)
    a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    h = 1e-5 * (a + a.conj().T) / 2
    w, v = np.linalg.eigh(h)
    u = np.array(CXGate().to_matrix()) @ (v @ np.diag(np.exp(1j * w)) @ v.conj().T)
    q = QuantumCircuit(2)
    q.h(0); q.unitary(u, [0, 1]); q.cx(0, 1); q.cx(0, 1); q.t(1)
    return q


def _pauli_evolution():
    q = QuantumCircuit(2)
    q.append(PauliEvolutionGate(SparsePauliOp(['XX', 'ZI', 'IY']), time=0.5), [0, 1]); q.cx(0, 1); q.cx(0, 1)
    return q


def _not_unitary():
    q = QuantumCircuit(1)
    q.append(UnitaryGate(np.diag([1.0, 1.0 + 5e-9]), check_input=False), [0]); q.h(0); q.h(0)
    return q


class ArrayGate(Gate):
    """A user gate whose matrix (rz(0.3)) is not its definition (rz(0.30001))."""

    def __init__(self):
        super().__init__('arrgate', 1, [])

    def __array__(self, dtype=None, copy=None):
        return np.diag([np.exp(-0.15j), np.exp(0.15j)])

    def _define(self):
        d = QuantumCircuit(1)
        d.rz(0.30001, 0)
        self.definition = d


class MatrixGate(Gate):
    """The same with an own to_matrix instead of __array__."""

    def __init__(self, name='matgate'):
        super().__init__(name, 1, [])

    def to_matrix(self):
        return np.diag([np.exp(-0.15j), np.exp(0.15j)])

    def _define(self):
        d = QuantumCircuit(1)
        d.rz(0.30001, 0)
        self.definition = d


def _with(gate, n=1):
    q = QuantumCircuit(max(2, n))
    q.h(0); q.append(gate, list(range(n))); q.cx(0, 1); q.cx(0, 1)
    return q


def _nested():
    inner = QuantumCircuit(1, name='inner')
    inner.append(ArrayGate(), [0])
    outer = QuantumCircuit(2, name='outer')
    outer.append(inner.to_gate(), [1])
    return _with(outer.to_gate(), 2)


BAD = {
    'unitary near CX': _near_cx,
    'PauliEvolutionGate': _pauli_evolution,
    'UnitaryGate not unitary': _not_unitary,
    'class with __array__': lambda: _with(ArrayGate()),
    'class with to_matrix': lambda: _with(MatrixGate()),
    'class named barrier': lambda: _with(MatrixGate('barrier')),
    'nested in plain gates': _nested,
    'controlled unitary': lambda: _with(UnitaryGate(np.diag([1, 1j])).control(1), 2),
    'pow @ swap from OpenQASM 3': lambda: qasm3.loads(POW3),
}


@pytest.mark.parametrize('name', sorted(BAD))
def test_shared_function_finds_the_gate(name):
    assert own_matrix_gate(BAD[name]()) is not None


def test_shared_function_accepts_ordinary_gates():
    q = QuantumCircuit(3, 3)
    q.h(0); q.cx(0, 1); q.rz(0.3, 1); q.ccx(0, 1, 2); q.append(ECRGate(), [0, 1]); q.rzx(0.2, 1, 2); q.mcx([0, 1], 2)
    q.append(CXGate(ctrl_state=0), [0, 1]); q.barrier(); q.measure(0, 0)
    sub = QuantumCircuit(2, name='mine')
    sub.h(0); sub.cx(0, 1)
    q.append(sub.to_gate(), [1, 2])
    assert own_matrix_gate(q) is None
    from qiskit import qasm2
    q2 = qasm2.loads('OPENQASM 2.0;\ninclude "qelib1.inc";\ngate mine a, b { h a; cx a, b; }\nqreg q[2];\nmine q[0], q[1];\n',
                     custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    assert own_matrix_gate(q2) is None


@pytest.mark.parametrize('name', sorted(BAD))
def test_no_strict_label_logical(name):
    qc = BAD[name]()
    with pytest.raises(EasyError) as e:
        optimize(qc, budget=10)
    assert 'own matrix' in e.value.message and e.value.code == easy.EXIT_NOT_PROVED
    assert 'decompose' in e.value.hint and 'may differ' in e.value.hint


@pytest.mark.parametrize('name', ['unitary near CX', 'PauliEvolutionGate', 'UnitaryGate not unitary', 'class with __array__',
                                  'pow @ swap from OpenQASM 3'])
@pytest.mark.parametrize('require_proof', [False, True])
def test_no_strict_label_on_a_chip(name, require_proof):
    with pytest.raises(EasyError) as e:
        optimize(BAD[name](), coupling_map='line:3', require_proof=require_proof)
    assert 'own matrix' in e.value.message


@pytest.mark.parametrize('name', ['unitary near CX', 'PauliEvolutionGate', 'class with to_matrix'])
def test_pass_and_plugin_leave_the_circuit_alone(name):
    from qiskit.transpiler import PassManagerConfig
    qc = BAD[name]()
    p = easy.QoptEasyPass()
    from qiskit.transpiler import PassManager
    out = PassManager([p]).run(qc)
    assert out == qc and p.last['status'] == 'UNCHANGED' and not p.last.proved and 'own matrix' in p.last['why']
    assert easy.pass_manager().run(qc) == qc
    out = easy.QoptEasyInitPlugin().pass_manager(PassManagerConfig(), 1).run(qc)
    assert Operator(out).equiv(Operator(qc))            # Qiskit's own init stage may rewrite it; qoptct proved nothing


def test_expand_custom_never_opens_such_a_gate():
    for name in sorted(BAD):
        with pytest.raises(Unsupported, match='own matrix'):
            expand_custom(BAD[name]())
    with pytest.raises(EasyError, match='own matrix'):
        easy.exact_text(_pauli_evolution())


def test_decomposed_circuit_is_optimized_and_the_proof_is_about_it():
    qc = _pauli_evolution().decompose()
    assert own_matrix_gate(qc) is None
    out, rep = optimize(qc, budget=10)
    assert rep.proved or rep['status'] == 'UNCHANGED'
    assert Operator(out).equiv(Operator(qc))
    assert not Operator(out).equiv(Operator(_pauli_evolution()))     # ... and not about the matrix gate (distance 0.43)


def test_provers_refuse_on_a_direct_call():
    lg = _not_unitary()
    comp = QuantumCircuit(1)
    assert rot_proof(lg, comp, [0], [0]) is None
    ok, lab = verify_formal(lg, comp, [0], [0])
    assert not str(lab).startswith('proved')


def test_check_walk_does_not_open_such_a_gate():
    from qoptct.rot.skelwalk import WalkFail, read_gates
    with pytest.raises(WalkFail):
        read_gates(POW3)


def test_cli_file_with_pow_gets_no_label(tmp_path):
    src, dst = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    src.write_text(POW3)
    for extra in ([], ['--require-proof']):
        r = run('optimize', src, '-o', dst, '--target', 'line:4', *extra)
        assert r.returncode == 2 and not dst.exists(), r.stdout + r.stderr
        assert 'own matrix' in r.stderr and 'PROVED' not in r.stdout
    r = run('hw', src, '--backend', 'line:4', '-o', dst, '--require-proof')
    assert r.returncode == 3 and not dst.exists() and 'own matrix' in r.stderr


# ------------------------------------------------------------------------------------------------ H2: the written file
def _bits(c):
    return [(i.operation.name, [c.find_bit(q).index for q in i.qubits], [struct.pack('<d', float(p)) for p in i.operation.params])
            for i in c.data]


def test_exporter_text_is_kept_when_it_is_exact():
    q = QuantumCircuit(3, 2)
    q.rz(0.3, 0); q.sx(0); q.x(1); q.cz(0, 1); q.rz(math.pi / 2, 2); q.cx(1, 2); q.measure(2, 0); q.measure(0, 1)
    text, writer = exact_qasm3(q)
    assert writer == 'qiskit.qasm3.dumps' and text == qasm3.dumps(q)
    assert same_circuit(q, qasm3.loads(text)) is None


def test_rounded_angles_are_written_digit_for_digit():
    q = QuantumCircuit(3, 2)
    q.rz(math.pi / 4 + 9e-10, 0); q.rz(1e-10, 1); q.rz(-9e-10, 2); q.rz(-0.0, 0); q.rz(-math.pi / 2 + 3e-10, 1)
    q.sx(0); q.x(1); q.cz(0, 1); q.append(ECRGate(), [1, 2]); q.id(0); q.u(0.1, 1e-10, 0.3, 2); q.barrier()
    q.measure(2, 0); q.measure(0, 1)
    assert same_circuit(q, qasm3.loads(qasm3.dumps(q))) is not None          # Qiskit's exporter rounds: not the circuit
    text, writer = exact_qasm3(q)
    assert writer == 'exact writer'
    back = qasm3.loads(text)
    assert same_circuit(q, back) is None
    rz = [i for i in _bits(back) if i[0] == 'rz']
    assert rz == [i for i in _bits(q) if i[0] == 'rz'] and len(rz) == 5
    assert [i.operation.name for i in back.data].count('ecr') == 1 and back.num_clbits == 2


def test_circuit_with_a_layout_is_written_exactly():
    """Found by the before / after run of FIX9: for a transpiled circuit (with a layout) Qiskit's exporter writes physical qubits
    `$k` and no register declaration; the exact writer declares one register for all qubits of the circuit."""
    from qiskit import transpile
    from qiskit.transpiler import CouplingMap
    q = QuantumCircuit(3)
    q.h(0); q.cx(0, 2); q.rz(math.pi / 4 + 9e-10, 2); q.cx(1, 2)
    for lay in ([2, 0, 1], [0, 1, 2], [1, 3, 4]):
        t = transpile(q, coupling_map=CouplingMap.from_line(5), basis_gates=['cz', 'rz', 'sx', 'x'], initial_layout=lay,
                      optimization_level=1, seed_transpiler=1)
        text, writer = exact_qasm3(t)
        back = qasm3.loads(text)
        assert writer == 'exact writer' and back.num_qubits == 5 and same_circuit(t, back) is None
        assert _bits(back) == _bits(t)


def test_same_circuit_sees_every_difference():
    def c(theta=0.3, gate='rz', wires=(0, 1)):
        q = QuantumCircuit(2)
        getattr(q, gate)(theta, 0); q.cz(*wires)
        return q
    assert same_circuit(c(), c()) is None
    assert 'bit for bit' in same_circuit(c(), c(theta=math.nextafter(0.3, 1)))
    assert same_circuit(c(), c(gate='rx')) is not None
    assert same_circuit(c(), c(wires=(1, 0))) is not None
    a = c(); a.x(0)
    assert same_circuit(c(), a) is not None
    e = QuantumCircuit(2); e.append(ECRGate(), [0, 1])
    fake = QuantumCircuit(2, name='ecr'); fake.cx(0, 1)
    f = QuantumCircuit(2); f.append(fake.to_gate(), [0, 1])
    assert 'definition' in same_circuit(e, f)                               # a gate of the same NAME is not the same gate


def test_no_file_when_no_exact_text_exists():
    from qiskit.circuit import Parameter
    q = QuantumCircuit(1); q.rz(Parameter('a'), 0)
    with pytest.raises(ExactFileError):
        exact_qasm3(q)
    q = QuantumCircuit(1); q.append(UnitaryGate(np.diag([1, 1j])), [0])
    with pytest.raises(ExactFileError):
        exact_qasm3(q)
    q = QuantumCircuit(2); q.append(CXGate(ctrl_state=0), [0, 1])
    with pytest.raises(ExactFileError):
        exact_qasm3(q)


def _layout_distance(logical, comp, init_map, final_map):
    """Distance of the claim `comp implements logical with the layout` (Qiskit Operator, operator norm, best global phase)."""
    n = logical.num_qubits
    used = sorted({comp.find_bit(q).index for ins in comp.data for q in ins.qubits} | set(init_map) | set(final_map))
    idx = {p: i for i, p in enumerate(used)}
    k = len(used)
    c2 = QuantumCircuit(k)
    for ins in comp.data:
        c2.append(ins.operation, [idx[comp.find_bit(q).index] for q in ins.qubits])
    V, U = Operator(c2).data, Operator(logical).data

    def iso(mp):
        J = np.zeros((2 ** k, 2 ** n))
        for x in range(2 ** n):
            J[sum(1 << idx[mp[i]] for i in range(n) if (x >> i) & 1), x] = 1
        return J
    A, B = iso(final_map) @ U, V @ iso(init_map)
    p0 = np.angle(np.vdot(A, B))
    return min(float(np.linalg.norm(B - np.exp(1j * (p0 + d)) * A, 2)) for d in np.linspace(-2e-8, 2e-8, 81))


def _aud9_h2_input(n=6):
    L = ['OPENQASM 2.0;', 'include "qelib1.inc";', 'qreg q[%d];' % n]
    L += ['h q[%d];' % i for i in range(n)] + ['cx q[%d],q[%d];' % (i, i + 1) for i in range(n - 1)]
    L += ['rz(%r) q[%d];' % (math.pi / 4 + 9e-10, i) for i in range(n)]
    return '\n'.join(L) + '\n'


def test_cli_target_file_is_the_proved_circuit(tmp_path):
    from qiskit import qasm2
    n = 6
    src, dst, rj = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    src.write_text(_aud9_h2_input(n))
    r = run('optimize', src, '-o', dst, '--target', 'line:%d' % n, '--report', rj)
    assert r.returncode == 0, r.stdout + r.stderr
    rep = json.loads(rj.read_text())
    assert rep['status'] in ('PROVED', 'PROVED-WITHIN-EPS') and 'bit for bit' in rep['output_file'] and 'output file' in r.stdout
    out = qasm3.loads(dst.read_text())
    logical = qasm2.loads(src.read_text(), custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    d = _layout_distance(logical, out, rep['init_map'], rep['final_map'])
    assert d <= 1e-9, d                                    # 0.11.0: n * 4.5e-10 (2.7e-9 for 6 qubits)
    # the same compiled circuit through Qiskit's exporter is measurably another circuit
    rounded = qasm3.loads(qasm3.dumps(out))
    assert same_circuit(out, rounded) is not None


def test_cli_hw_file_is_the_proved_circuit(tmp_path):
    from qiskit import qasm2
    n = 6
    src, dst, rj = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    src.write_text(_aud9_h2_input(n))
    r = run('hw', src, '--backend', 'line:%d' % n, '-o', dst, '--report', rj, '--require-proof')
    assert r.returncode == 0, r.stdout + r.stderr
    rep = json.loads(rj.read_text())
    assert rep['verification'].startswith('proved') and 'bit for bit' in r.stdout
    out = qasm3.loads(dst.read_text())
    logical = qasm2.loads(src.read_text(), custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    assert _layout_distance(logical, out, rep['init_map'], rep['final_map']) <= 1e-9
