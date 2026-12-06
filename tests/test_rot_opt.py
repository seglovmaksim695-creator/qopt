"""R4: `qoptct rot optimize` and QoptRotPass: results are proved, Parameters survive, bad outputs are never accepted."""
import json
import math
import random

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager

from qoptct.rot import cli as rotcli
from qoptct.rot.angle import Ang
from qoptct.rot.opt import cancel, cx_cost, cx_pass, name_gates, optimize_prims
from qoptct.rot.qasm import loads
from qoptct.rot.sympath import prove
from qoptct.qiskit_qopt import QoptRotPass

H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[3];\n'


def equal_up_to_phase(a, b, bind=None):
    if bind:
        a = a.assign_parameters({p: bind[p.name] for p in a.parameters}) if a.parameters else a
        b = b.assign_parameters({p: bind[p.name] for p in b.parameters}) if b.parameters else b
    A, B = Operator(a).data, Operator(b).data
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return abs(abs(ph) - 1) < 1e-8 and np.allclose(B, ph * A, atol=1e-8)


def prims_of(text):
    c = loads(text)
    return c.prims()


def test_cancel_inverse_neighbours():
    n, pr = prims_of(H2 + 'cx q[0],q[1];\nu1(0.3) q[0];\ncx q[0],q[1];\nh q[2];\nh q[2];\n')
    out = cancel(pr)
    assert [p for p in out if p[0] in ('cx', 'h')] == []          # u1 on the control commutes with the CX
    n, pr = prims_of(H2 + 'cx q[0],q[1];\nu1(0.3) q[1];\ncx q[0],q[1];\n')
    assert sum(p[0] == 'cx' for p in cancel(pr)) == 2             # a phase on the target does NOT commute


def test_cx_pass_reduces_and_keeps_meaning():
    # two CX ladders computing the same parity twice: GraySynth needs fewer CX
    t = H2 + 'cx q[0],q[1];\ncx q[1],q[2];\nrz(0.4) q[2];\ncx q[1],q[2];\ncx q[0],q[1];\n' \
            'cx q[0],q[1];\ncx q[1],q[2];\nrz(0.7) q[2];\ncx q[1],q[2];\ncx q[0],q[1];\n'
    n, pr = prims_of(t)
    out = optimize_prims(n, pr)
    assert cx_cost(out) < cx_cost(pr)
    r = prove(n, out, pr, 30)
    assert r['verdict'] == 'PROVED'


def test_name_gates():
    t = H2 + 'u1(pi) q[0];\nu1(pi/2) q[0];\nu1(-pi/2) q[1];\nu1(pi/4) q[1];\nu1(-pi/4) q[2];\nu1(2*pi) q[2];\nu1(0.3) q[2];\n'
    c = loads(t)
    names = [g[0] for g in name_gates(c.gates)]
    assert names == ['z', 's', 'sdg', 't', 'tdg', 'p' if False else 'u1']


def run_cli(tmp_path, text, *extra):
    i, o, r = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    i.write_text(text)
    code = rotcli.main(['optimize', str(i), '-o', str(o), '--report', str(r)] + list(extra))
    return code, o.read_text(), json.loads(r.read_text())


def test_cli_optimize_proved(tmp_path):
    t = H2 + 'rz(0.3) q[0];\ncx q[0],q[1];\nrz(0.4) q[1];\ncx q[0],q[1];\nrz(0.5) q[0];\nrz(pi/2) q[2];\nh q[2];\nh q[2];\n'
    code, out, rep = run_cli(tmp_path, t)
    assert code == 0 and rep['status'] == 'PROVED' and rep['verification'] == 'proved-exact'
    assert rep['after']['arbitrary'] <= rep['before']['arbitrary']
    assert rep['after']['cx_total'] <= rep['before']['cx_total']
    assert 'rz(pi/2)' not in out and 's q[2]' in out            # Clifford angle written as s, the h h pair is gone
    assert out.count('h q[2]') == 0


def test_cli_symbolic_parameters_kept(tmp_path):
    t = ('OPENQASM 3.0;\ninclude "stdgates.inc";\ninput float[64] a;\ninput float[64] b;\nqubit[2] q;\n'
         'rz(a) q[0];\ncx q[0],q[1];\nrz(b) q[1];\ncx q[0],q[1];\nrz(a) q[0];\nrz(2*b) q[1];\n')
    code, out, rep = run_cli(tmp_path, t)
    assert code == 0 and rep['status'] == 'PROVED'
    assert 'input float[64] a' in out and 'input float[64] b' in out
    assert rep['after']['arbitrary'] < rep['before']['arbitrary']


def test_cli_wrong_result_never_written(tmp_path, monkeypatch):
    """If the optimizer returned a wrong circuit the INPUT is written back (exit 2), never the wrong one."""
    t = H2 + 'rz(0.3) q[0];\ncx q[0],q[1];\nrz(0.4) q[1];\n'

    def bad(n, prims, cx=True, work=5e7):
        return [p for p in prims if p[0] != 'cx']              # drops a CX: not equal
    monkeypatch.setattr(rotcli, 'optimize_prims', bad)
    code, out, rep = run_cli(tmp_path, t)
    assert code == 0 and rep['stage'] == 'fold-only'            # the bad full stage is dropped, the fold stage is proved
    assert rep['stages_tried'][0][1] == 'NOT_PROVED'
    monkeypatch.setattr(rotcli, 'fold', lambda n, prims: bad(n, prims))      # now every stage is wrong
    code, out, rep = run_cli(tmp_path, t)
    assert code == 2 and out == t and rep['verification'] == 'input-returned'


def test_cli_canary_angle_changed_not_proved(tmp_path, monkeypatch):
    t = H2 + 'rz(0.3) q[0];\ncx q[0],q[1];\nrz(0.4) q[1];\ncx q[0],q[1];\n'

    def bad(n, prims, cx=True, work=5e7):
        from qoptct.rot.fold import fold
        res = fold(n, prims)
        return [(p[0], p[1], p[2] + Ang({'rad': 0.001})) if p[0] == 'ph' and p[2].c.get('rad') else p for p in res]
    monkeypatch.setattr(rotcli, 'optimize_prims', bad)
    code, out, rep = run_cli(tmp_path, t, '--no-cx')
    # the optimize stage is dropped; the fold-only stage (correct) is proved instead
    assert rep['stage'] in ('fold-only', 'none')
    if code == 0:
        assert rep['stages_tried'][0][1] != 'PROVED'


def test_cli_random_circuits_equal(tmp_path):
    rng = random.Random(5)
    for k in range(6):
        lines = []
        for _ in range(25):
            r = rng.random()
            a, b = rng.sample(range(3), 2)
            if r < 0.3:
                lines.append('cx q[%d],q[%d];' % (a, b))
            elif r < 0.6:
                lines.append('rz(%s) q[%d];' % (rng.choice(['0.3', '0.7', 'pi/2', 'pi/4', '-0.3', 'pi']), a))
            elif r < 0.8:
                lines.append('h q[%d];' % a)
            else:
                lines.append('x q[%d];' % a)
        t = H2 + '\n'.join(lines) + '\n'
        code, out, rep = run_cli(tmp_path, t)
        if code == 0:
            assert equal_up_to_phase(__import__('qiskit').qasm2.loads(t), __import__('qiskit').qasm2.loads(out))
        else:
            assert out == t


# ------------------------------------------------------------------ plugin
def test_plugin_keeps_parameters_and_proves():
    a, b = Parameter('a'), Parameter('b')
    qc = QuantumCircuit(3)
    qc.rz(a, 0); qc.cx(0, 1); qc.rz(b, 1); qc.cx(0, 1); qc.rz(0.3, 0); qc.rz(2 * a, 0)
    qc.h(2); qc.cx(0, 2); qc.cx(0, 2); qc.rz(math.pi / 2, 2)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert {x.name for x in out.parameters} == {'a', 'b'}
    assert p.last['verification'] in ('proved-exact', 'proved-within-eps') and p.last['replaced'] == 1
    assert p.last['cx_after'] < p.last['cx_before']
    for bind in ({'a': 0.37, 'b': -1.2}, {'a': 2.0, 'b': 0.1}):
        assert equal_up_to_phase(qc, out, bind)


def test_plugin_not_wall_between_measurements():
    a = Parameter('a')
    qc = QuantumCircuit(2, 2)
    qc.rz(a, 0); qc.rz(a, 0); qc.cx(0, 1); qc.cx(0, 1)
    qc.measure(0, 0)
    qc.rz(0.5, 1); qc.rz(0.25, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    ops = out.count_ops()
    assert ops.get('cx', 0) == 0 and ops['measure'] == 1
    assert out.num_parameters == 1


def test_plugin_unchanged_when_nothing_to_gain():
    qc = QuantumCircuit(2)
    qc.h(0); qc.cx(0, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert out == qc and p.last['verification'] is None and not p.last['verified']


def test_plugin_rejects_unproved_replacement(monkeypatch):
    """A wrong replacement must not be accepted: break the optimizer, the run stays as it is."""
    import qoptct.rot.opt as ro
    monkeypatch.setattr(ro, 'optimize_prims', lambda n, prims, cx=True, work=5e7: [p for p in prims if p[0] != 'cx'])
    qc = QuantumCircuit(2)
    qc.rz(0.3, 0); qc.cx(0, 1); qc.rz(0.4, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert out == qc and p.last['replaced'] == 0


def test_plugin_canary_angle_off_not_replaced(monkeypatch):
    import qoptct.rot.opt as ro
    from qoptct.rot.fold import fold

    def bad(n, prims, cx=True, work=5e7):
        return [(p[0], p[1], p[2] + Ang({'rad': 1e-6})) if p[0] == 'ph' and not p[2].c.get('pi') else p for p in fold(n, prims)]
    monkeypatch.setattr(ro, 'optimize_prims', bad)
    qc = QuantumCircuit(2)
    qc.rz(0.3, 0); qc.rz(0.4, 0); qc.cx(0, 1)
    p = QoptRotPass()
    out = PassManager([p]).run(qc)
    assert out == qc and p.last['replaced'] == 0


def test_plugin_deterministic():
    a = Parameter('a')
    qc = QuantumCircuit(4)
    for i in range(3):
        qc.cx(i, i + 1); qc.rz(a * (i + 1), i + 1); qc.cx(i, i + 1)
    for i in range(3):
        qc.cx(i, i + 1); qc.rz(a * (i + 1), i + 1); qc.cx(i, i + 1)
    o1 = PassManager([QoptRotPass()]).run(qc)
    o2 = PassManager([QoptRotPass()]).run(qc)
    assert o1 == o2


# ------------------------------------------------------------------ native CX cost of the expansions (R4)
@pytest.mark.parametrize('name,nq,cx', [('cz', 2, 1), ('ccx', 3, 6), ('ccz', 3, 6), ('cswap', 3, 8)])
def test_expansion_keeps_native_cx_cost_and_unitary(name, nq, cx):
    from qoptct.rot.circuit import expand, to_qiskit
    qc = QuantumCircuit(nq)
    getattr(qc, name)(*range(nq))
    prims = expand(name, tuple(range(nq)), [])
    assert sum(p[0] == 'cx' for p in prims) + 2 * sum(len(p[1]) - 1 for p in prims if p[0] == 'ph') == cx
    assert equal_up_to_phase(qc, to_qiskit(nq, prims))


def test_optimize_never_adds_cx_on_cz_and_toffoli_circuits(tmp_path):
    t = H2 + 'cz q[0],q[1];\nccx q[0],q[1],q[2];\nrz(0.3) q[2];\ncz q[1],q[2];\n'
    code, out, rep = run_cli(tmp_path, t)
    assert code == 0 and rep['after']['cx_total'] <= 1 + 6 + 1
