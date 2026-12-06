# SPDX-License-Identifier: Apache-2.0
"""FIX2: one standard-reading gate (qoptct.stdgate) for every command that reads OpenQASM text and may say PROVED.
Regression tests for the audit holes H1 (AUD1 K1), H2 (FIX1), H3, H4, H5 (AUD2): never PROVED there."""
import pytest
from qoptct.qsource import QasmText as QT

pytest.importorskip('qiskit')

from fractions import Fraction  # noqa: E402

from qoptct import stdgate  # noqa: E402
from qoptct.rot.angle import Ang  # noqa: E402

Q2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[1];\n'
Q3 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[1] q;\n'
BIG2 = Q2 + 'u1(1e20+1000.5) q[0];\nu1(-1e20) q[0];\n'
BIG3 = Q3 + 'p(1e20+1000.5) q[0];\np(-1e20) q[0];\n'
TAN2 = Q2 + 'u1(3e9 + tan(pi/8)) q[0];\nu1(-3e9) q[0];\n'
INVPI2 = Q2 + 'u1(1e9/pi) q[0];\n'
E2 = Q2 + 'u1((1e20+pi/4)-1e20) q[0];\n'
E3 = Q3 + 'p((1e20+pi/4)-1e20) q[0];\n'
T2 = Q2 + 't q[0];\n'
T3 = Q3 + 't q[0];\n'
P1 = 'OPENQASM 3.0; include "stdgates.inc"; qubit[2] q; x q[1];\nh q[0];\n'
P2 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nbarrier q[0]; x q[1];\nh q[0];\n'
REF_H = '.v a b\nBEGIN\nH a\nEND\n'


def _fold_status(text):
    from qoptct.rot.cli import fold_text
    try:
        out, rep = fold_text(text)
    except Exception as e:  # noqa: BLE001 -- a refusal (Unsupported) is not PROVED
        return 'ERR:%s' % type(e).__name__
    return rep['status']


# ------------------------------------------------------------------------------------------- the angle scan
@pytest.mark.parametrize('expr', ['1e20+1000.5', '2000000', '1024*1024*1024', '(1024*1024*2+pi)-2097152',
                                  'sin(0.3)', 'tan(pi/8)', 'sqrt(2)', '1/pi', '2/(pi+1)', 'pi**0.5', '5%3', 'foo'])
def test_scan_refuses(expr):
    with pytest.raises(stdgate.Refused):
        stdgate.scan_angles(Q2 + 'u1(%s) q[0];\n' % expr)


@pytest.mark.parametrize('expr', ['pi/4', '-3*pi/8', '0.7853981633974483', '1/3', '2**-5*pi', 'pi*3/8'])
def test_scan_accepts(expr):
    assert stdgate.scan_angles(Q2 + 'u1(%s) q[0];\n' % expr) == 1


def test_scan_gate_parameters_bounded_through_calls():
    t = Q3 + 'gate g(a) x { p(a*1000) x; }\ng(2000) q[0];\n'
    with pytest.raises(stdgate.Refused):
        stdgate.scan_angles(t)
    assert stdgate.scan_angles(Q3 + 'gate g(a) x { p(a/2) x; }\ng(pi/4) q[0];\n') == 2


def test_scan_xor_in_oq3_angle_refused():
    with pytest.raises(stdgate.Refused):
        stdgate.scan_angles(Q3 + 'p(2^3) q[0];\n')


# ------------------------------------------------------------------------------------------- absolute tolerance
def test_angle_close_is_absolute_and_exact():
    a = Ang({'rad': Fraction(10 ** 20) + Fraction(2001, 2)})
    b = Ang({'rad': Fraction(float(1e20))})
    assert stdgate.angle_close(a, b) is False          # the old relative tolerance (1e-9 * 1e20) accepted it
    assert stdgate.angle_close(Ang.pi(Fraction(1, 4)), Ang({'rad': Fraction(0.7853981633974483)})) is True
    assert stdgate.angle_close(Ang.pi(2), Ang()) is True                 # modulo 2 pi
    assert stdgate.angle_close(Ang.pi(1), Ang()) is False


# ------------------------------------------------------------------------------------------- H3: rot fold
@pytest.mark.parametrize('text', [BIG2, BIG3, TAN2, INVPI2, E2, E3])
def test_h3_rot_fold_not_proved(text):
    assert _fold_status(text) != 'PROVED'


def test_h3_from_sympy_refuses_nonlinear_constants():
    import sympy
    from qoptct.rot.angle import from_sympy
    from qoptct.rot.circuit import Unsupported
    for e in (1 / sympy.pi, sympy.tan(sympy.pi / 8), sympy.sin(sympy.pi / 4), sympy.sqrt(sympy.pi)):
        with pytest.raises(Unsupported):
            from_sympy(sympy.expand(e))
    assert from_sympy(sympy.pi / 4) == Ang.pi(Fraction(1, 4))


def test_h3_canary_without_scan_the_absolute_comparison_still_refuses(monkeypatch):
    monkeypatch.setattr(stdgate, 'scan_angles', lambda text: 0)
    for text in (BIG2, BIG3, E3):
        assert _fold_status(text) != 'PROVED'


# ------------------------------------------------------------------------------------------- H5: dyadic prove
@pytest.mark.parametrize('a,b', [(E2, T2), (E3, T3)])
def test_h5_dyadic_not_proved(a, b):
    from qoptct.dyadic import prove_qasm
    assert prove_qasm(QT(a), QT(b), budget_sec=30)['verdict'] != 'PROVED'


def test_h5_canary_without_scan(monkeypatch):
    from qoptct.dyadic import prove_qasm
    monkeypatch.setattr(stdgate, 'scan_angles', lambda text: 0)
    assert prove_qasm(QT(E3), QT(T3), budget_sec=30)['verdict'] != 'PROVED'


def test_h2_dyadic_integer_division_not_proved():
    from qoptct.dyadic import prove_qasm
    assert prove_qasm(QT(Q3 + 'p(1/2*pi) q[0];\n'), QT(Q3 + 's q[0];\n'), budget_sec=30)['verdict'] != 'PROVED'


def test_dyadic_normal_input_still_proved():
    from qoptct.dyadic import prove_qasm
    r = prove_qasm(QT(Q3 + 'p(pi/8) q[0];\np(pi/8) q[0];\n'), QT(Q3 + 't q[0];\n'), budget_sec=30)
    assert r['verdict'] == 'PROVED'
    r = prove_qasm(QT(Q2 + 'u1(0.39269908169872414) q[0];\nu1(pi/8) q[0];\n'), QT(T2), budget_sec=30)
    assert r['verdict'] == 'PROVED'


def test_dyadic_exact_phase_needs_oq3_and_agreement():
    from qoptct.dyadic import prove_qasm
    assert prove_qasm(QT(T2), QT(T2), phase='exact', budget_sec=30)['verdict'] == 'UNKNOWN'
    assert prove_qasm(QT(T3), QT(T3), phase='exact', budget_sec=30)['verdict'] == 'PROVED'


# ------------------------------------------------------------------------------------------- H4: qoptct prove
@pytest.fixture
def ref_h(tmp_path):
    p = tmp_path / 'ref.qc'
    p.write_text(REF_H)
    return str(p)


@pytest.mark.parametrize('text', [P1, P2])
def test_h4_verify_reads_every_statement(text, ref_h):
    from qoptct.verify import prove
    from qoptct.verify._parse import parse_qasm_text
    N, nb, ops = parse_qasm_text(text)
    assert ops == [('G', 'x', (1,)), ('G', 'h', (0,))]
    from qoptct.qsource import QasmText
    assert prove(QasmText(text), ref_h, budget_sec=60)['status'] != 'PROVED'


def test_h4_verify_still_proves_the_correct_text(ref_h):
    from qoptct.verify import prove
    from qoptct.qsource import QasmText
    r = prove(QasmText('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\n'), ref_h, budget_sec=60)
    assert r['status'] == 'PROVED' and r['standard_reader']['agree']


def test_h4_condition_precedence_is_openqasm3():
    from qoptct.verify._parse import cond_poly
    v = lambda k: 1 << k  # noqa: E731
    assert cond_poly('c[1] ^ c[2] & c[3]', v) == cond_poly('c[1] ^ (c[2] & c[3])', v)
    assert cond_poly('c[1] & c[2] ^ c[3]', v) == cond_poly('(c[1] & c[2]) ^ c[3]', v)
    assert cond_poly('c[1] ^ c[2] && c[3]', v) == cond_poly('(c[1] ^ c[2]) && c[3]', v)


def test_h4_parser_rejects_hidden_or_unbalanced_statements():
    from qoptct.verify._parse import parse_qasm_text
    for bad in ['OPENQASM 3.0;\nqubit[1] q;\n/* x q[0];\n', 'OPENQASM 3.0;\nqubit[1] q;\nqubit[1] r;\n',
                'OPENQASM 3.0;\nqubit[1] q;\ngate g a { x a; }\n']:
        with pytest.raises(ValueError):
            parse_qasm_text(bad)
    N, nb, ops = parse_qasm_text('OPENQASM 3.0;\nqubit[1] q; /* h q[0]; */ x q[0]; // z q[0];\n')
    assert ops == [('G', 'x', (0,))]


def test_conditions_qiskit_cannot_read_use_the_reference_parser():
    from qoptct.verify._parse import parse_qasm_text
    t = ('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\nbit[3] c;\nh q[0];\nc[0] = measure q[0];\n'
         'c[1] = measure q[1];\nif (c[0] ^ c[1] && c[0]) { x q[2]; }\n')
    r = stdgate.check(t, lambda: stdgate.from_verify(*parse_qasm_text(t)), angle_free_fallback=True)
    assert r['agree'] and 'openqasm3' in r['reader']
    # our reading with the OLD precedence (^ before &) would differ from the standard one: the gate sees it
    t2 = ('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[4] q;\nbit[3] c;\nh q[0];\nc[0] = measure q[0];\n'
          'c[1] = measure q[1];\nc[2] = measure q[2];\nif (c[0] ^ c[1] & c[2]) { x q[3]; }\n')
    N, nb, ops = parse_qasm_text(t2)
    r = stdgate.check(t2, lambda: stdgate.from_verify(N, nb, ops), angle_free_fallback=True)
    assert r['agree']
    wrong = [op if op[0] != 'IF' else ('IF', '(c[0] ^ c[1]) & c[2]', op[2]) for op in ops]
    r = stdgate.check(t2, lambda: stdgate.from_verify(N, nb, wrong), angle_free_fallback=True)
    assert not r['agree']


def test_rot_fold_normal_input_still_proved():
    assert _fold_status(Q3 + 'rz(pi/4) q[0];\nrz(pi/4) q[0];\n') == 'PROVED'
    assert _fold_status(Q2 + 'u1(0.1) q[0];\nu1(0.2) q[0];\n') == 'PROVED'
