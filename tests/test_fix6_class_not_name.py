"""FIX6 (AUD6 H1, H1b, H2, H3): a gate is a library gate only by its Qiskit CLASS, never by its name.

Every test states a soundness claim: no 'proved' status for a circuit that Qiskit executes differently."""
import numpy as np
import pytest
from qiskit import QuantumCircuit, qasm3
from qiskit.circuit import Gate
from qiskit.circuit.library import CXGate, HGate, TGate
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager

from qoptct.rot.qasm import expand_custom, from_qiskit_circ, std_name


def dist(a, b):
    A, B = Operator(a).data, Operator(b).data
    t = np.trace(B.conj().T @ A)
    ph = t / abs(t) if abs(t) > 1e-12 else 1.0
    return float(np.linalg.norm(A - ph * B, 2))


def fake_t():
    """a user gate that only carries the name 't' (its definition is H)"""
    d = QuantumCircuit(1)
    d.h(0)
    g = Gate('t', 1, [])
    g.definition = d
    return g


QASM3_U = """OPENQASM 3.0;
include "stdgates.inc";
gate u(t, p, l) a { U(p, t, l) a; }
qubit[2] q;
u(0.3, 0.2, 0.1) q[0];
u(-0.3, -0.1, -0.2) q[0];
cx q[0], q[1];
rz(0.25) q[1];
cx q[0], q[1];
"""


def test_std_name_is_by_class():
    class MyT(TGate):
        pass
    assert std_name(TGate()) == 't' and std_name(CXGate()) == 'cx' and std_name(HGate()) == 'h'
    assert std_name(fake_t()) is None
    assert std_name(MyT()) is None
    assert std_name(CXGate(ctrl_state=0)) is None
    assert std_name(TGate().to_mutable()) == 't'
    g = Gate('cx', 2, [])
    assert std_name(g) is None


def test_expand_custom_reads_definition():
    qc = QuantumCircuit(1)
    qc.append(fake_t(), [0])
    out = expand_custom(qc)
    assert [std_name(i.operation) for i in out.data] == ['h']
    assert dist(qc, out) < 1e-12
    from qoptct.rot.circuit import Unsupported
    with pytest.raises(Unsupported):       # never read as the library T; a wall
        from_qiskit_circ(qc)


def test_qoptrotpass_user_t_not_proved():
    from qoptct.qiskit_qopt import QoptRotPass
    qc = QuantumCircuit(1)
    qc.append(fake_t(), [0])
    qc.append(fake_t(), [0])
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert dist(qc, out) < 1e-9, 'output differs from the input as Qiskit executes it'
    assert not p.last.get('replaced') or p.last['verification'] in ('proved-exact', 'proved-within-eps')


def test_qoptrotpass_user_t_walls():
    """the user gate is a wall: nothing is merged across or into it"""
    from qoptct.qiskit_qopt import QoptRotPass
    qc = QuantumCircuit(2)
    qc.rz(0.3, 0)
    qc.append(fake_t(), [0])
    qc.rz(0.4, 0)
    qc.cx(0, 1)
    qc.cx(0, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert dist(qc, out) < 1e-9
    assert sum(1 for i in out.data if i.operation.name == 't' and std_name(i.operation) is None) == 1


def test_qoptrotpass_qasm3_user_u():
    from qoptct.qiskit_qopt import QoptRotPass
    qc = qasm3.loads(QASM3_U)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert dist(qc, out) < 1e-9


def test_qoptpass_user_t_not_replaced():
    from qoptct.qiskit_qopt import QoptPass
    qc = QuantumCircuit(2)
    for _ in range(2):
        qc.append(fake_t(), [0])
    qc.cx(0, 1)
    qc.t(1)
    qc.cx(0, 1)
    qc.t(1)
    p = QoptPass()
    out = PassManager([p]).run(qc)
    assert dist(qc, out) < 1e-9, 'QoptPass changed the circuit that Qiskit executes (H1b)'


def test_stdgate_reader_kinds_by_class():
    """a user gate named like a barrier / measurement is not one"""
    from qoptct.stdgate import _kind
    d = QuantumCircuit(1)
    d.x(0)
    g = Gate('barrier', 1, [])
    g.definition = d
    h = Gate('measure', 1, [])
    h.definition = d
    assert _kind(g) is None and _kind(h) is None
    qc = QuantumCircuit(1, 1)
    qc.barrier()
    qc.measure(0, 0)
    assert [_kind(i.operation) for i in qc.data] == ['barrier', 'measure']


def test_blockcert_names_from_class_and_wrong_synth_rejected():
    from qoptct.rot import blocks as B
    from qoptct.rot.blockcert import gate_list
    qc = QuantumCircuit(2)
    qc.append(fake_t(), [0])
    qc.cx(0, 1)
    qc.t(1)
    names = [g[0] for g in gate_list(qc)]
    assert names[1] == 'cx' and names[2] == 't'
    assert names[0].startswith('?'), names           # never the library name 't'
    # a certificate cannot take a user gate as a member of a block
    SRC = """OPENQASM 3.0;
include "stdgates.inc";
gate u(t, p, l) a { U(p, t, l) a; }
qubit[2] q;
u(0.3, 0.2, 0.1) q[0];
cx q[0], q[1];
cx q[0], q[1];
"""

    def name_synth(ops, mem, qs, gl):
        new = []
        for i in mem:
            nm, w, cl, prm, cond = gl[i]
            if nm == 'u' or nm.startswith('?u'):          # a WRONG synthesiser that follows the name
                th, ph, la = prm
                new += [('rz', w, (la,)), ('ry', w, (th,)), ('rz', w, (ph,))]
            elif nm == 'cx':
                new.append(('cx', w, prm))
            else:
                return None
        return new, 0, 2
    real = B.synth_block
    B.synth_block = name_synth
    try:
        out, rep = B.optimize_blocks_text(SRC, None, 20.0, '1e-9')
    finally:
        B.synth_block = real
    if out is not None:
        from qiskit import qasm3 as q3
        assert dist(q3.loads(SRC), q3.loads(out)) < 1e-6, rep.get('blocks_stage')


def test_blockcert_wall_fingerprints_differ():
    from qoptct.rot.blockcert import gate_list
    d = QuantumCircuit(1)
    d.x(0)
    other = Gate('t', 1, [])
    other.definition = d
    a = QuantumCircuit(1)
    a.append(fake_t(), [0])
    b = QuantumCircuit(1)
    b.append(other, [0])
    assert gate_list(a)[0][0] != gate_list(b)[0][0]


def test_check_perm_user_swap_refused():
    from qoptct.check.core import PermError, check_texts
    IN = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\nrz(0.3) q[1];\n'
    OUT = ('OPENQASM 3.0;\ngate h a { U(pi/2, 0, pi) a; }\ngate rz(t) a { U(0, 0, t) a; }\ngate swap a, b { }\n'
           'qubit[2] q;\nh q[0];\nrz(0.3) q[1];\n')
    r0 = check_texts(IN, OUT, '1e-9', budget=10.0, perm=None)
    assert r0['status'] in ('PROVED', 'PROVED-WITHIN-EPS', 'UNKNOWN')
    with pytest.raises(PermError):
        check_texts(IN, OUT, '1e-9', budget=10.0, perm=[1, 0])
    OUT2 = OUT.replace('gate swap a, b { }', '/* x */ gate  swap a,b { }')
    with pytest.raises(PermError):
        check_texts(IN, OUT2, '1e-9', budget=10.0, perm=[1, 0])


def test_check_perm_library_swap_still_works():
    from qoptct.check.core import check_texts
    IN = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\nrz(0.3) q[1];\n'
    OUT = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\nrz(0.3) q[1];\nswap q[0],q[1];\n'
    assert check_texts(IN, OUT, '1e-9', budget=10.0, perm=[1, 0])['status'] in ('PROVED', 'PROVED-WITHIN-EPS')
    assert check_texts(IN, OUT, '1e-9', budget=10.0, perm=None)['status'] != 'PROVED'
