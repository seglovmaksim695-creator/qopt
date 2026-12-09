# SPDX-License-Identifier: Apache-2.0
"""R6: certified 2-qubit block resynthesis (qoptct.rot.blockcert, qoptct.rot.blocks) with canaries."""
import math
import random
from fractions import Fraction

import numpy as np
import pytest

pytest.importorskip('qiskit')
from qiskit import QuantumCircuit, qasm2
from qiskit.circuit.library import standard_gates as sg
from qiskit.quantum_info import Operator

from qoptct.rot import blockcert as bc
from qoptct.rot import blocks as bl

CLS = {'h': sg.HGate, 'x': sg.XGate, 'y': sg.YGate, 'z': sg.ZGate, 's': sg.SGate, 'sdg': sg.SdgGate, 't': sg.TGate,
       'tdg': sg.TdgGate, 'sx': sg.SXGate, 'sxdg': sg.SXdgGate, 'p': sg.PhaseGate, 'u1': sg.U1Gate, 'rz': sg.RZGate,
       'rx': sg.RXGate, 'ry': sg.RYGate, 'u': sg.UGate, 'u3': sg.U3Gate, 'u2': sg.U2Gate, 'id': sg.IGate,
       'cx': sg.CXGate, 'cz': sg.CZGate, 'swap': sg.SwapGate}
NP = {'p': 1, 'u1': 1, 'rz': 1, 'rx': 1, 'ry': 1, 'u': 3, 'u3': 3, 'u2': 2}
PERM = [0, 2, 1, 3]


@pytest.mark.parametrize('name', sorted(CLS))
def test_gate_matrix_matches_qiskit(name):
    rng = random.Random(5)
    prm = [rng.uniform(-9, 9) for _ in range(NP.get(name, 0))]
    qs = [0, 1] if name in bc.GATES_2Q else [1]
    qc = QuantumCircuit(2)
    qc.append(CLS[name](*prm), qs)
    M, r = bc.gates_matrix([(name, tuple(qs), prm)], (0, 1))
    A = np.array([[bc._mid_float(M[i][j]) for j in range(4)] for i in range(4)])
    assert np.abs(A - Operator(qc).data[np.ix_(PERM, PERM)]).max() < 1e-14
    assert r < 1 << 60                      # radius tiny (unit 2^-160)


def test_block_bound_basics():
    same = [('rz', (0,), [0.3]), ('cx', (0, 1), [])]
    assert bc.block_bound(same, same, (0, 1)) < Fraction(1, 10 ** 25)
    assert bc.block_bound([('h', (0,), []), ('h', (0,), [])], [], (0, 1)) < Fraction(1, 10 ** 25)
    assert bc.block_bound([('t', (0,), [])] * 8, [], (0, 1)) < Fraction(1, 10 ** 25)
    # T^7 is not the identity: the true distance is 2 sin(pi/16) = 0.3902 (eigenphases 0, -pi/4).  V22: the bound is now in
    # the operator norm (was Frobenius, > 0.7); it must stay >= the truth and is tight
    b7 = bc.block_bound([('t', (0,), [])] * 7, [], (0, 1))
    assert Fraction(39018, 100000) < b7 < Fraction(3903, 10000)
    # a global phase is free, a 1e-9 shift of an angle is not
    assert bc.block_bound([('rz', (0,), [0.3])], [('p', (0,), [0.3])], (0, 1)) < Fraction(1, 10 ** 25)
    b = bc.block_bound([('rz', (0,), [0.3])], [('rz', (0,), [0.3 + 1e-9])], (0, 1))
    # true distance 2 sin(1e-9 / 4) = 5.0e-10 (V22 operator norm; the Frobenius bound was ~1.4e-9)
    assert Fraction(49, 10 ** 11) < b < Fraction(51, 10 ** 11)


def test_many_hadamards_do_not_blow_up_the_bound():
    h = [('h', (0,), [])] * 600 + [('cx', (0, 1), [])] * 2
    assert bc.block_bound(h, [], (0, 1)) < Fraction(1, 10 ** 30)


def _gl(text):
    return bc.gate_list(qasm2.loads(text, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS))


HEAD = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[3];\n'


def test_certify_accepts_correct_replacement_and_commuting_gap():
    mid = _gl(HEAD + 'h q[0];\nx q[2];\ncx q[0],q[1];\nh q[0];\nh q[0];\ncx q[0],q[1];\n')
    # block {0,2,3,4,5}? no: members 0 (h q0), 2, 3, 4, 5 ; gate 1 (x q2) lies in between and touches no earlier member wire
    plan = [([0, 2, 3, 4, 5], 1)]
    fin = _gl(HEAD + 'x q[2];\nh q[0];\n')
    # members: h cx h h cx = h . (cx . cx) -> h q0 :  new block = [h q0]; gather at the last member -> after x q2
    c = bc.certify(mid, fin, plan, 3, 3)
    assert c['total'] < Fraction(1, 10 ** 30)


def test_certify_canaries_are_rejected():
    mid = _gl(HEAD + 'h q[0];\ncx q[0],q[1];\ncx q[0],q[1];\nt q[2];\n')
    plan = [([0, 1, 2], 1)]
    ok = _gl(HEAD + 'h q[0];\nt q[2];\n')
    assert bc.certify(mid, ok, plan, 3, 3)['total'] < Fraction(1, 10 ** 30)
    wrong_block = _gl(HEAD + 'x q[0];\nt q[2];\n')                       # block replaced by something else
    assert bc.certify(mid, wrong_block, plan, 3, 3)['total'] > Fraction(1, 2)
    with pytest.raises(bc.CertError):                                     # an UNCHANGED gate was altered
        bc.certify(mid, _gl(HEAD + 'h q[0];\ntdg q[2];\n'), plan, 3, 3)
    with pytest.raises(bc.CertError):                                     # an unchanged angle differs in the last bit
        m2 = _gl(HEAD + 'rz(0.3) q[2];\ncx q[0],q[1];\ncx q[0],q[1];\n')
        f2 = _gl(HEAD + 'rz(0.30000000000000004) q[2];\n')
        bc.certify(m2, f2, [([1, 2], 0)], 3, 3)
    with pytest.raises(bc.CertError):                                     # extra gate in the final circuit
        bc.certify(mid, _gl(HEAD + 'h q[0];\nt q[2];\nx q[1];\n'), plan, 3, 3)
    with pytest.raises(bc.CertError):                                     # wrong number of qubits
        bc.certify(mid, ok, plan, 3, 2)
    with pytest.raises(bc.CertError):                                     # block on three wires
        bc.certify(_gl(HEAD + 'cx q[0],q[1];\ncx q[1],q[2];\n'), _gl(HEAD), [([0, 1], 0)], 3, 3)
    with pytest.raises(bc.CertError):                                     # gap gate shares a wire with an earlier member
        m3 = _gl(HEAD + 'h q[0];\ncx q[0],q[2];\ncx q[0],q[1];\n')
        bc.certify(m3, _gl(HEAD + 'cx q[0],q[2];\n'), [([0, 2], 0)], 3, 3)
    with pytest.raises(bc.CertError):                                     # measurement inside a block
        m4 = qasm2.loads(HEAD + 'creg c[1];\nmeasure q[0] -> c[0];\ncx q[0],q[1];\n')
        bc.certify(bc.gate_list(m4), bc.gate_list(m4), [([0, 1], 0)], 3, 3)
    with pytest.raises(bc.CertError):                                     # the same index twice
        bc.certify(mid, ok, [([0, 1], 1), ([1, 2], 1)], 3, 3)


def _random_block_qasm(ncx=6, seed=3, n=3, measure=False):
    rng = random.Random(seed)
    lines = ['OPENQASM 2.0;', 'include "qelib1.inc";', 'qreg q[%d];' % n]
    if measure:
        lines.append('creg c[%d];' % n)
    for _ in range(ncx):
        for q in (0, 1):
            lines.append('u3(%r,%r,%r) q[%d];' % (rng.uniform(-3, 3), rng.uniform(-3, 3), rng.uniform(-3, 3), q))
        lines.append('cx q[%d],q[%d];' % ((0, 1) if rng.random() < .5 else (1, 0)))
    lines.append('rz(0.7) q[2];' if n > 2 else 'h q[0];')
    if measure:
        lines += ['measure q[%d] -> c[%d];' % (i, i) for i in range(n)]
    return '\n'.join(lines) + '\n'


def _opdist(a, b):
    from qoptct.rot.blocks import read_text
    A = Operator(read_text(a).remove_final_measurements(inplace=False)).data
    B = Operator(read_text(b).remove_final_measurements(inplace=False)).data
    tr = np.trace(B.conj().T @ A)
    return np.linalg.norm(A - tr / abs(tr) * B, 2)


def _cx(text):
    from qoptct.rot.blocks import read_text
    return sum(i.operation.name == 'cx' for i in read_text(text).data)


@pytest.mark.parametrize('measure', [False, True])
def test_pipeline_resynthesises_a_block(measure):
    text = _random_block_qasm(measure=measure)
    out, rep = bl.optimize_blocks_text(text)
    assert out is not None and rep['status'] == 'PROVED-WITHIN-EPS' and rep['verification'] == 'proved-within-eps'
    assert _cx(out) <= 3 < _cx(text)
    assert float(Fraction(rep['bound_upper'].replace('e', 'e'))) < 1e-12
    assert _opdist(text, out) < 1e-12
    assert rep['blocks_stage']['certified'] is True
    if measure:
        assert out.count('measure') == 3


def test_pipeline_wrong_synthesis_is_not_accepted(monkeypatch):
    text = _random_block_qasm()
    real = bl.synth_block

    def bad(ops, mem, qs, gl):
        r = real(ops, mem, qs, gl)
        if r is None:
            return r
        new, a, b = r
        new = [(n, w, tuple(p + 1e-6 for p in prm)) if n == 'rz' else (n, w, prm) for n, w, prm in new]
        return new, a, b
    monkeypatch.setattr(bl, 'synth_block', bad)
    out, rep = bl.optimize_blocks_text(text)
    assert rep.get('status') != 'PROVED-WITHIN-EPS'                  # per-block bound > 1e-12: block dropped
    assert rep['blocks_stage'].get('rejected_bound', 0) >= 1
    assert out is not None and _cx(out) == _cx(text)                 # the stage-A result (equal CX here) stands
    assert _opdist(text, out) < 1e-12
    # a looser per-block tolerance lets the block through but the TOTAL must still be <= eps
    monkeypatch.setattr(bl, 'TOL_BLOCK', 1.0)
    monkeypatch.setattr(bl, 'blocks_pass', lambda qc, tol_block=1.0, objective='cx': real_pass(qc, 1.0, objective))
    out2, rep2 = bl.optimize_blocks_text(text, eps='1e-9')
    assert rep2.get('status') != 'PROVED-WITHIN-EPS'
    assert rep2['blocks_stage'].get('certified') is False and 'exceeds' in rep2['blocks_stage']['why']
    assert _opdist(text, out2) < 1e-12


def real_pass(qc, tol, objective='cx'):
    # the original blocks_pass body is replaced by the monkeypatch above; call the module-level original saved at import
    return _ORIG(qc, tol, objective)


_ORIG = bl.blocks_pass


def test_pipeline_leaves_alone_what_it_cannot_improve():
    text = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nh q[0];\ncx q[0],q[1];\n'
    out, rep = bl.optimize_blocks_text(text)
    assert rep['status'] == 'PROVED' and rep['verification'] == 'proved-exact'
    assert _cx(out) == 1


def test_cli_blocks_flag(tmp_path, capsys):
    from qoptct.rot.cli import main
    src = tmp_path / 'a.qasm'
    dst = tmp_path / 'b.qasm'
    src.write_text(_random_block_qasm())
    rc = main(['optimize', str(src), '-o', str(dst), '--blocks', '--report', str(tmp_path / 'r.json')])
    assert rc == 0 and 'PROVED-WITHIN-EPS' in capsys.readouterr().out
    assert _cx(dst.read_text()) <= 3
