# SPDX-License-Identifier: Apache-2.0
"""T1: `rot optimize --best` (qoptct.rot.best): certified fixed point, cz -> cx, single-qubit runs merged into u."""
import numpy as np
import pytest

pytest.importorskip('qiskit')

from qiskit import QuantumCircuit, qasm2, qasm3  # noqa: E402
from qiskit.circuit.library import UGate  # noqa: E402
from qiskit.quantum_info import Operator  # noqa: E402

from qoptct.rot.best import _pick, cz2cx_pass, merge1q_pass, optimize_best_text  # noqa: E402
from qoptct.rot.blockcert import CertError, certify, gate_list  # noqa: E402
from qoptct.rot.blocks import read_text  # noqa: E402
from qoptct.rot.cli import optimize_text  # noqa: E402
from qoptct.rot.depth import count_text  # noqa: E402


def dist(a, b):
    qa = read_text(a).remove_final_measurements(inplace=False)
    qb = read_text(b).remove_final_measurements(inplace=False)
    A, B = Operator(qa).data, Operator(qb).data
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return float(np.max(np.abs(B - ph * A)))


WSTATE = '''OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
ry(1.9106332362490186) q[0];
ch q[0],q[1];
ccx q[0],q[1],q[2];
x q[0];
x q[1];
cx q[0],q[1];
'''

TROT = '''OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
h q[0]; t q[1]; rz(0.3) q[2];
cx q[0],q[1]; rz(0.7) q[1]; cx q[0],q[1];
cx q[1],q[2]; rz(0.2) q[2]; cx q[1],q[2];
h q[0]; h q[1];
cx q[0],q[1]; rz(0.5) q[1]; cx q[0],q[1];
cx q[1],q[0]; ry(0.4) q[0]; cx q[1],q[0];
cz q[1],q[2]; s q[2]; h q[2]; t q[2];
'''


@pytest.mark.parametrize('text', [WSTATE, TROT])
def test_best_equal_and_not_worse_than_plain(text):
    out, rep = optimize_best_text(text)
    assert out is not None
    assert dist(text, out) < 1e-9
    d_text, _ = optimize_text(text)
    cx_d, dep_d = count_text(d_text)
    cx_b, dep_b = count_text(out)
    assert cx_b <= cx_d
    assert (cx_b, dep_b) <= (cx_d, dep_d)
    if rep['status'] == 'PROVED-WITHIN-EPS':
        assert float(rep['bound_upper']) <= 1e-9


def test_best_reduces_wstate():
    out, rep = optimize_best_text(WSTATE)
    assert rep['status'] == 'PROVED-WITHIN-EPS'
    assert count_text(out)[0] < count_text(WSTATE)[0]


def _merged(qc):
    out, plan, info = merge1q_pass(qc)
    return out, plan, info


def test_merge1q_certified_and_canary():
    qc = QuantumCircuit(2)
    qc.h(0)
    qc.t(0)
    qc.rz(0.3, 0)
    qc.cx(0, 1)
    qc.s(1)
    qc.h(1)
    out, plan, info = _merged(qc)
    assert info['merged'] == 2
    txt = qasm2.dumps(out)
    qn = read_text(txt)
    cert = certify(gate_list(qc), gate_list(qn), plan, 2, 2)
    assert cert['total'] < 1e-12
    assert dist(qasm2.dumps(qc), txt) < 1e-12
    # canary: one merged u with a wrong angle must give a large bound
    bad = qn.copy_empty_like()
    for k, ins in enumerate(qn.data):
        if ins.operation.name == 'u' and k == 0:
            th, ph, la = (float(p) for p in ins.operation.params)
            bad.append(UGate(th + 1e-6, ph, la), ins.qubits)
        else:
            bad.append(ins)
    cert2 = certify(gate_list(qc), gate_list(read_text(qasm2.dumps(bad))), plan, 2, 2)
    assert cert2['total'] > 1e-7


def test_cz2cx_certified():
    qc = QuantumCircuit(3)
    qc.cz(0, 2)
    qc.ry(0.4, 2)
    qc.cz(1, 2)
    out, plan, info = cz2cx_pass(qc)
    assert info['cz'] == 2
    qn = read_text(qasm3.dumps(out))
    cert = certify(gate_list(qc), gate_list(qn), plan, 3, 3)
    assert cert['total'] < 1e-30
    # canary: wrong orientation (cx on the other wire) is refused by the bound
    bad = qn.copy_empty_like()
    for ins in qn.data:
        if ins.operation.name == 'cx':
            bad.cx(ins.qubits[1], ins.qubits[0])
        else:
            bad.append(ins)
    cert2 = certify(gate_list(qc), gate_list(read_text(qasm3.dumps(bad))), plan, 3, 3)
    assert cert2['total'] > 0.1


SPOOFS = [
    # Qiskit's OpenQASM 2 reader (LEGACY_CUSTOM_INSTRUCTIONS) reads these names as ITS library gates and ignores the file's
    # definition; our reader uses the definition.  HOLES T1-H1: dev `--blocks` certified Qiskit's meaning (PROVED-WITHIN-EPS
    # for a circuit at distance 0.2 .. 1.9 from the file).  Now no certified stage runs without a confirmed input reading.
    ('gate sxdg a { h a; }', 'sxdg q[0];\nt q[0];\nh q[0];\ncx q[0],q[1];\ncx q[0],q[1];\nsxdg q[1];\ncx q[0],q[1];\n'
     'sxdg q[0];\ncx q[1],q[0];\ncx q[0],q[1];\n'),
    ('gate p(t) a { rz(2*t) a; }', 'h q[0];\np(0.3) q[0];\nh q[0];\ncx q[0],q[1];\np(0.2) q[1];\ncx q[0],q[1];\n'
     'cx q[1],q[0];\ncx q[0],q[1];\n'),
    ('gate sx a { x a; }', 'sx q[0];\nt q[0];\ncx q[0],q[1];\nsx q[1];\ncx q[0],q[1];\ncx q[1],q[0];\ncx q[0],q[1];\n'),
    ('gate u(a,b,c) q { h q; }', 'u(0.1,0.2,0.3) q[0];\nt q[0];\ncx q[0],q[1];\nu(0.1,0.2,0.3) q[1];\ncx q[0],q[1];\n'
     'cx q[1],q[0];\ncx q[0],q[1];\n'),
]


@pytest.mark.parametrize('defn,body', SPOOFS)
def test_spoofed_legacy_names_never_certified(defn, body):
    from qoptct.rot.blocks import optimize_blocks_text
    text = 'OPENQASM 2.0;\ninclude "qelib1.inc";\n%s\nqreg q[2];\n%s' % (defn, body)
    for f in (optimize_blocks_text, optimize_best_text):
        out, rep = f(text)
        assert out is None, (f.__name__, rep.get('status'))
        assert rep.get('status') not in ('PROVED', 'PROVED-WITHIN-EPS')


def test_certificate_refuses_reordered_unchanged_gates():
    qc = QuantumCircuit(2)
    qc.h(0)
    qc.t(0)
    qc.cx(0, 1)
    qc.h(1)
    out, plan, info = merge1q_pass(qc)
    qn = read_text(qasm2.dumps(out))
    gl = gate_list(qn)
    gl2 = [gl[1], gl[0]] + gl[2:]                  # swap the merged u with the cx: not the certified structure
    with pytest.raises(CertError):
        certify(gate_list(qc), gl2, plan, 2, 2)


def test_pick_balanced_rule():
    a = (10, 100, 'a')       # fewest CX but far deeper
    b = (12, 20, 'b')
    assert _pick([a, b], trade_depth=True)[2] == 'b'       # the T1 rule is now behind --trade-depth (L8)
    assert _pick([a, b])[2] == 'a'                         # default: the fewest CX
    c = (10, 21, 'c')        # one more layer for two CX: CX first
    assert _pick([c, b], trade_depth=True)[2] == 'c'
    assert _pick([c, b])[2] == 'c'


ROUNDING = '''OPENQASM 3.0;
include "stdgates.inc";
qubit[3] q;
rx(33*pi/32 - 1.570796326794897) q[2];
h q[0];
cx q[0], q[1];
cx q[1], q[0];
cx q[0], q[1];
cx q[1], q[0];
rx(33*pi/32 - 1.570796326794897) q[2];
'''


def test_writer_rounding_of_unchanged_gates_is_certified():
    # Qiskit's writer prints the unchanged rx as 17*pi/32 (1 ulp away); the step must still be certified, with a tiny bound
    from fractions import Fraction
    from qoptct.rot.best import _blocks_step, _certified_step, _rounding_blocks
    txt, bound, info = _certified_step(ROUNDING, _blocks_step('cx'))
    assert txt is not None and info['replaced'] >= 1
    assert Fraction(0) <= bound < Fraction(1, 10 ** 12)
    assert dist(ROUNDING, txt) < 1e-12
    # the absorber only takes gates with the same name and wires
    a = [('rx', (2,), (), (1.0,), ''), ('h', (0,), (), (), '')]
    assert _rounding_blocks(a, [('rx', (2,), (), (1.0000000000000002,), ''), ('h', (0,), (), (), '')], []) == [([0], 1)]
    assert _rounding_blocks(a, [('ry', (2,), (), (1.0,), ''), ('h', (0,), (), (), '')], []) == []
    assert _rounding_blocks(a, [('rx', (1,), (), (1.0,), ''), ('h', (0,), (), (), '')], []) == []
