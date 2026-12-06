# SPDX-License-Identifier: Apache-2.0
"""FIX3 regressions (audit AUD3): H6 (a PATH with a newline was proved as text), H7 (the angle tolerance of the
standard-reading gate was per angle and added up over the circuit), kprove exit code on OpenQASM 2 input."""
import os

import pytest

from qoptct.qsource import QasmText, read_source

HDR = 'OPENQASM 3;\ninclude "stdgates.inc";\n'


def _odd_path(tmp_path, spelled, content):
    """A file whose NAME spells OpenQASM text (first line of the path becomes a // comment), content = `content`.
    -> the argument as a user would type it ('//...')."""
    p = os.path.join(str(tmp_path), '\n' + spelled)
    with open(p, 'w') as fh:
        fh.write(content)
    return '/' + p


def test_read_source_reads_the_file_whatever_its_name(tmp_path):
    p = _odd_path(tmp_path, HDR + 'qubit[2] q;\ncx q[0], q[1];\n', HDR + 'qubit[2] q;\n')
    assert read_source(p) == HDR + 'qubit[2] q;\n'
    assert read_source(QasmText('abc')) == 'abc'
    with pytest.raises(FileNotFoundError):
        read_source(HDR + 'qubit[1] q;\n')          # plain str = path, even if it looks like text


def test_h6_kprove_exact2_reads_the_file(tmp_path):
    from qoptct.verify.kprove import kprove
    p = _odd_path(tmp_path, HDR + 'qubit[2] q;\ncx q[0], q[1];\n', HDR + 'qubit[2] q;\n')   # file: identity
    ref = tmp_path / 'ref.qc'
    ref.write_text('.v a b\n.i a b\nBEGIN\ntof a b\nEND\n')
    for engine in ('exact2', 'auto'):
        r = kprove(p, str(ref), engine=engine, budget_sec=30)
        assert r['status'] == 'REFUTED', (engine, r)


def test_h6_aprove_reads_the_file(tmp_path):
    from qoptct.verify.algebra import aprove
    from qoptct.verify.kprove import kprove
    p = _odd_path(tmp_path, HDR + 'qubit[2] q;\ncx q[0], q[1];\n', HDR + 'qubit[2] q;\n')
    spec = dict(inputs={'x': [0]}, outputs={'out': [1]}, claims=['out == x'])
    assert aprove(p, spec)['status'] == 'REFUTED'
    assert kprove(p, spec=spec, engine='algebra')['status'] == 'REFUTED'
    assert aprove(QasmText(HDR + 'qubit[2] q;\ncx q[0], q[1];\n'), spec)['status'] == 'PROVED'


def test_h6_dyadic_reads_the_file(tmp_path):
    from qoptct.dyadic.cli import main
    p = _odd_path(tmp_path, HDR + 'qubit[1] q;\nh q[0];\n', HDR + 'qubit[1] q;\n')
    ref = tmp_path / 'h.qasm'
    ref.write_text(HDR + 'qubit[1] q;\nh q[0];\n')
    assert main(['prove', p, '--reference', str(ref)]) == 1          # REFUTED: the file is the identity
    assert main(['prove', p, '--qft']) == 1


def test_h6_apis_take_text_only_explicitly(tmp_path):
    from qoptct.verify.exact2 import prove_degree2
    from qoptct.verify.compose import lift, LiftError
    from qoptct.dyadic import prove_qasm
    t = HDR + 'qubit[2] q;\ncx q[0], q[1];\n'
    ref = '.v a b\n.i a b\nBEGIN\ntof a b\nEND\n'
    assert prove_degree2(t, QasmText(ref))['status'] == 'ERROR'                 # a str is a path
    assert prove_degree2(QasmText(t), QasmText(ref))['status'] == 'PROVED'
    with pytest.raises(LiftError):
        lift(t)
    assert prove_qasm(t, QasmText(t))['verdict'] == 'ERROR'
    assert prove_qasm(QasmText(t), QasmText(t))['verdict'] == 'PROVED'


def test_h6_qasmfile_existing_path_is_a_file(tmp_path):
    from qoptct.verify._parse import QasmFile
    p = _odd_path(tmp_path, HDR + 'qubit[2] q;\ncx q[0], q[1];\n', HDR + 'qubit[2] q;\n')
    with QasmFile(p) as f:
        assert open(f).read() == HDR + 'qubit[2] q;\n'
    with QasmFile(QasmText('x')) as f:
        assert open(f).read() == 'x'


def test_prove_cmd_content_is_never_a_path(tmp_path, monkeypatch):
    """`qoptct prove A ref`, A's content is one line naming another (correct) circuit file: the content must be
    proved (unreadable -> not PROVED), never the file it names (FIX3; the same in 16f0054 gave PROVED)."""
    from qoptct import qopt_core
    if not qopt_core.contrib_available('verify'):
        pytest.skip('qoptct.verify not installed')
    good = tmp_path / 'good.qasm'
    good.write_text(HDR + 'qubit[2] q;\ncx q[0], q[1];\n')
    a = tmp_path / 'a.qasm'
    a.write_text(str(good))
    ref = tmp_path / 'ref.qc'
    ref.write_text('.v a b\n.i a b\nBEGIN\ntof a b\nEND\n')
    monkeypatch.chdir(tmp_path)
    assert qopt_core.prove_cmd(str(good), str(ref), False, 60)['status'] == 'PROVED'
    assert qopt_core.prove_cmd(str(a), str(ref), False, 60)['status'] != 'PROVED'


# ------------------------------------------------------------------------------------------- H7: one tolerance
E = '((141543.4163764 + 0.3303083) - 141543.7466847 + 0.25)*pi'     # exactly pi/4; Qiskit's float is off by ~9e-11


def _rep(n):
    return HDR + 'qubit[1] q;\n' + ('p(%s) q[0];\n' % E) * n


def test_h7_tolerance_is_for_the_whole_circuit():
    from qoptct import stdgate
    from qoptct.rot.qasm import loads
    for n, ok in ((1, True), (10, True), (100, False), (8000, False)):
        t = _rep(n)
        r = stdgate.check(t, stdgate.from_rot(loads(t, terminal_measure='keep')))
        assert r['agree'] is ok, (n, r)


def test_h7_rot_fold_not_proved_when_errors_add_up():
    from qoptct.rot.cli import fold_text
    out, rep = fold_text(_rep(1), None, 30.0)
    assert rep['status'] == 'PROVED'
    out, rep = fold_text(_rep(200), None, 30.0)
    assert rep['status'] != 'PROVED' and out is None


def test_h7_angle_diff_sums_parameters():
    from fractions import Fraction
    from qoptct import stdgate
    from qoptct.rot.angle import Ang
    a = Ang({'pi': Fraction(1, 4), 'p:x': Fraction(1)})
    b = Ang({'pi': Fraction(1, 4), 'p:x': Fraction(1) + Fraction(1, 10 ** 12)})
    assert stdgate.angle_diff(a, b) == Fraction(1, 10 ** 12)
    assert stdgate.angle_close(Ang.pi(2), Ang()) is True                 # modulo 2 pi


def test_dense_check_has_no_relative_tolerance():
    from qoptct import stdgate
    assert stdgate.DENSE_ATOL <= 1e-9


# ------------------------------------------------------------------------------------- kprove on OpenQASM 2
def test_kprove_openqasm2_is_an_input_error(tmp_path):
    from qoptct.verify.kprove import main, kprove
    q = tmp_path / 'in.qasm'
    q.write_text('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\ncx q[0],q[1];\n')
    ref = tmp_path / 'ref.qc'
    ref.write_text('.v a b\n.i a b\nBEGIN\ntof a b\nEND\n')
    assert main([str(q), str(ref)]) == 3
    assert kprove(str(q), str(ref))['status'] == 'ERROR'
