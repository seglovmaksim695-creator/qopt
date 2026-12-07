"""FIX1: `qoptct rot fold` must never answer PROVED for a file that a standard reader (Qiskit) reads as another
circuit (audit AUD1, finding K1: `n/d` of integers is INTEGER division in OpenQASM 3)."""
import math
import os
import random
import re
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from qoptct.qsource import QasmText as QT
from qiskit import qasm2, qasm3
from qiskit.quantum_info import Operator

from qoptct.rot import cli as rotcli
from qoptct.rot import qasm as rq
from qoptct.rot.angle import Ang
from qoptct.rot.qasm import Circ, QasmError, Unsupported, dumps, loads
from qoptct.rot.stdcheck import check_text, flatten, qiskit_read

BENCH = Path(os.environ.get('QOPT_R2_BENCH', Path(__file__).resolve().parent / '_mqt_bench_not_shipped'))
INTFRAC = re.compile(r'(?<![\w.])(\d+)/(\d+)(?![\w.])')          # an integer literal divided by an integer literal
H3 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\n'
H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\n'


def _p3(expr, pre=''):
    return loads(H3 + pre + 'p(%s) q[0];\n' % expr)


def _qk_val(text):
    qc = qiskit_read(text)[0]
    return float(flatten(qc).data[0].operation.params[0])


def _unitary(qc):
    from qoptct.rot.stdcheck import _unitary_part
    return Operator(_unitary_part(qc))


# ------------------------------------------------------------------------------------------- reading: types
@pytest.mark.parametrize('expr', ['7/2', '-7/2', '(-7)/2', '7/-2', '1/2*pi', '7*2/4', '-(7/2)', '2**-1', '2^3',
                                  '49994146434234449/18014398509481984', '9007199254740993', '1/3 + pi'])
def test_qasm3_integer_arithmetic_that_is_not_exact_is_refused(expr):
    with pytest.raises(Unsupported):
        _p3(expr)


@pytest.mark.parametrize('expr,want', [('6/2', 3.0), ('pi*1/2', math.pi / 2), ('7/2.0', 3.5), ('7.0/2', 3.5),
                                       ('3*pi/8', 3 * math.pi / 8), ('-6/3', -2.0), ('1/2.5', 0.4),
                                       ('11*pi/8 + 2.5', 11 * math.pi / 8 + 2.5), ('2**3*pi/16', math.pi / 2)])
def test_qasm3_accepted_expressions_mean_what_the_standard_reader_reads(expr, want):
    c = _p3(expr)
    a = c.gates[0][2][0]
    got = float(a.c.get('pi', 0)) * math.pi + float(a.c.get('rad', 0))
    assert abs(got - want) < 1e-12
    if '**' not in expr:                                      # Qiskit's importer has no ** at all
        assert abs(_qk_val(H3 + 'p(%s) q[0];\n' % expr) - got) < 1e-12


def test_qasm2_is_real_arithmetic():
    for expr, want in (('7/2', 3.5), ('1/2*pi', math.pi / 2), ('2^3', 8.0), ('-7/2', -3.5)):
        a = loads(H2 + 'u1(%s) q[0];\n' % expr, snap=False).gates[0][2][0]
        got = float(a.c.get('pi', 0)) * math.pi + float(a.c.get('rad', 0))
        assert abs(got - want) < 1e-12, expr
        assert abs(_qk_val(H2 + 'u1(%s) q[0];\n' % expr) - want) < 1e-12, expr
    with pytest.raises(Unsupported):                          # read as 2**53 by Qiskit: refused
        loads(H2 + 'u1(9007199254740993) q[0];\n')


def test_qasm3_declarations_and_gate_parameters_follow_the_types():
    with pytest.raises(Unsupported):
        _p3('n/2', 'const int n = 7;\n')                     # integer division of a const int
    a = _p3('n/2*pi', 'const int n = 6;\n').gates[0][2][0]
    assert a == Ang.pi(3)
    with pytest.raises(Unsupported):
        _p3('x', 'const float[32] x = 0.1;\n')               # single precision: the value would be rounded
    with pytest.raises(Unsupported):
        _p3('n', 'const int[8] n = 300;\n')                  # does not fit
    with pytest.raises(Unsupported):
        _p3('x', 'const float x = 7/2;\n')
    # a gate parameter is an angle (float): g(7) with p(a/2) is 3.5, exactly as Qiskit reads it
    t = H3 + 'gate g(a) r { p(a/2) r; }\ng(7) q[0];\n'
    assert loads(t).gates[0][2][0] == Ang({'rad': Fraction(7, 2)})
    assert abs(_qk_val(t) - 3.5) < 1e-12
    with pytest.raises(Unsupported):
        loads(H3 + 'gate g(a) r { p(a) r; }\ng(7/2) q[0];\n')
    with pytest.raises(Unsupported):
        loads(H3 + 'gphase(7/2);\n')


# ------------------------------------------------------------------------------------------- V1: ctrl @ u3 / U
@pytest.mark.parametrize('call', ['ctrl @ u3(0.3, 0.2, 0.1) q[0], q[1];', 'ctrl @ U(0.3, 0.2, 0.1) q[0], q[1];',
                                  'negctrl @ u3(0.3, 0.2, 0.1) q[0], q[1];', 'ctrl @ u2(0.2, 0.1) q[0], q[1];',
                                  'ctrl @ inv @ u3(0.3, 0.2, 0.1) q[0], q[1];'])
def test_ctrl_over_u3_u2_U_is_refused(call):
    with pytest.raises(Unsupported):
        loads(H3 + call + '\n')
    with pytest.raises(Unsupported):
        loads(H3 + 'gate g r { U(0.3, 0.2, 0.1) r; }\nctrl @ g q[0], q[1];\n')


def test_uncontrolled_u3_in_qasm3_never_claims_the_global_phase():
    out, rep = rotcli.fold_text(H3 + 'u3(0.3, 0.2, 0.1) q[0];\nrz(0.5) q[1];\nrz(0.25) q[1];\n')
    assert rep['status'] == 'PROVED' and rep['up_to_global_phase'] is True
    assert rep['reading']['n_phase_convention'] == 1


# ------------------------------------------------------------------------------------------- writing
def _consts(seed, k=60):
    rng = random.Random(seed)
    out = [Fraction(0.1) + Fraction(0.2), Fraction(49994146434234449, 18014398509481984), Fraction(1, 3),
           -Fraction(10479187514664929, 2251799813685248), Fraction(2 ** 60 + 1, 2 ** 70)]
    for _ in range(k):
        x = sum(Fraction(rng.uniform(-4, 4)) for _ in range(rng.randint(2, 5)))
        out.append(x / rng.choice([1, 2, 4, 8]))
    return out


@pytest.mark.parametrize('version', [2, 3])
def test_writer_never_writes_integer_division_and_both_readers_agree(version):
    for i, r in enumerate(_consts(version)):
        for A in (Ang({'rad': r}), Ang({'rad': r, 'pi': Fraction(3, 8)}), Ang({'pi': r})):
            c = Circ(1, [('p', (0,), (A,))], A if version == 3 else None)
            t = dumps(c, version, exact=True)
            assert not INTFRAC.search(t), t
            back = loads(t, snap=False)
            exact = rq._float_terms(abs(r)) is not None or max(abs(r.numerator), r.denominator) <= rq.INT_LIMIT
            if exact:
                assert back.gates == c.gates, (r, t)
            chk = check_text(t, back)
            assert chk['agree'] and chk['method'] == 'structure', (t, chk)


def test_float_terms_are_exact():
    for r in _consts(7):
        fl = rq._float_terms(r)
        if fl is not None:
            assert sum(Fraction(f) for f in fl) == r and len(fl) <= 4
    assert rq._float_terms(Fraction(1, 3)) is None


# ------------------------------------------------------------------------------------------- fold end to end
def _assert_proved_means_qiskit_equal(text, out, rep):
    """PROVED => the Qiskit reading of the output equals the Qiskit reading of the input (Operator)."""
    a = flatten(qiskit_read(text)[0])
    b = flatten(qiskit_read(out)[0])
    if a.num_qubits > 10:
        return
    if a.parameters or b.parameters:
        rng = random.Random(1)
        val = {p.name: rng.uniform(-3, 3) for p in list(a.parameters) + list(b.parameters)}
        a = a.assign_parameters({p: val[p.name] for p in a.parameters})
        b = b.assign_parameters({p: val[p.name] for p in b.parameters})
    A, B = _unitary(a), _unitary(b)
    assert A.equiv(B, atol=1e-8), rep.get('input')
    if rep['up_to_global_phase'] is False:
        assert np.allclose(A.data, B.data, atol=1e-8)


def test_k1_regression_mqt_randomcircuit_8():
    f = BENCH / 'qasm3' / 'randomcircuit_8_num.qasm'
    if not f.exists():
        pytest.skip('MQT Bench set not generated')
    text = f.read_text()
    out, rep = rotcli.fold_text(text)
    assert rep['status'] == 'PROVED'
    assert not INTFRAC.search(out)
    assert rep['standard_reader']['output']['agree'] and 'up_to_global_phase' in rep
    _assert_proved_means_qiskit_equal(text, out, rep)


def _random_float_circuit(rng, version, nq=3, ng=14):
    L = [H3.replace('qubit[2]', 'qubit[%d]' % nq) if version == 3 else H2.replace('q[2]', 'q[%d]' % nq)]
    for _ in range(ng):
        k = rng.random()
        a, b = rng.randrange(nq), rng.randrange(nq)
        x = rng.uniform(-7, 7)
        if k < 0.35:
            L.append('%s(%r) q[%d];' % (rng.choice(['rz', 'p'] if version == 3 else ['rz', 'u1']), x, a))
        elif k < 0.5:
            L.append('h q[%d];' % a)
        elif k < 0.65 and a != b:
            L.append('cx q[%d], q[%d];' % (a, b))
        elif k < 0.8 and a != b:
            L.append('crz(%r) q[%d], q[%d];' % (x, a, b))
        else:
            L.append('rz(%r*pi/%d + %r) q[%d];' % (rng.randint(-9, 9), rng.choice([1, 2, 4, 8, 3]), x, a))
    return '\n'.join(L) + '\n'


@pytest.mark.parametrize('version', [2, 3])
def test_random_float_circuits_proved_means_equal_for_qiskit(version):
    rng = random.Random(100 + version)
    proved = 0
    for _ in range(40):
        text = _random_float_circuit(rng, version)
        out, rep = rotcli.fold_text(text)
        if rep['status'] == 'PROVED':
            proved += 1
            assert not INTFRAC.search(out)
            _assert_proved_means_qiskit_equal(text, out, rep)
    assert proved >= 10


def test_canary_old_writer_and_old_reader_are_caught_by_the_standard_reader(monkeypatch):
    """Put the K1 bug back (writer: n/d of integers; reader: real division in OpenQASM 3): the proof on our own
    reading then succeeds, and the independent Qiskit reading must stop the PROVED."""
    real_dumps = rotcli.dumps

    def old_dumps(circ, version=3, exact=False, wrec=None, allow_free_params=False):
        t = real_dumps(circ, version, exact, wrec, allow_free_params)
        return re.sub(r'(\d+)\.0/(\d+)\.0', r'\1/\2', t)
    monkeypatch.setattr(rotcli, 'dumps', old_dumps)
    real_value = rq._Reader.value
    monkeypatch.setattr(rq._Reader, 'value', lambda self, text, env=None: rq.eval_expr(
        text, self.lookup_factory(env), self.rec, 2))
    text = H3 + 'p(1.0/3) q[0];\np(1.0/3) q[0];\n'
    # sanity: the old writer really writes 2/3 here and the old reader proves it
    c = loads(text, terminal_measure='keep')
    assert '2/3' in old_dumps(rq.prims_to_circ(2, rotcli.fold(*c.prims()), 'p'), 3, exact=True)
    out, rep = rotcli.fold_text(text)
    assert out is None and rep['status'] == 'NOT_PROVED'
    assert 'standard reader' in rep['why']
    assert rep['proof']['verdict'] == 'PROVED'           # our own proof passed: only the Qiskit reading stopped it
    monkeypatch.setattr(rq._Reader, 'value', real_value)


def _bench_files():
    if not BENCH.exists():
        return []
    return sorted(BENCH.glob('qasm3/*.qasm')) + sorted(BENCH.glob('qasm2/*.qasm'))


@pytest.mark.parametrize('f', _bench_files(), ids=lambda p: p.parent.name + '/' + p.name)
def test_bench_proved_means_operator_of_qiskit_reading_equal(f):
    text = f.read_text()
    try:
        out, rep = rotcli.fold_text(text, budget=30)
    except (Unsupported, QasmError):
        return
    if rep['status'] != 'PROVED':
        return
    assert not INTFRAC.search(out) or out.lstrip().startswith('OPENQASM 2')
    _assert_proved_means_qiskit_equal(text, out, rep)


# ------------------------------------------------------------------------------------------- the same hole in dyadic
def test_dyadic_reader_refuses_integer_division_in_qasm3():
    """`qoptct dyadic prove` read `p(1/2*pi)` (OpenQASM 3) as S and answered PROVED against `s`, while every standard
    reader reads p(0) (FIX1, HOLES.md H2).  Now refused; OpenQASM 2 keeps real arithmetic."""
    from qoptct.dyadic import parse_qasm, Unsupported as DUnsupported
    from qoptct.dyadic.api import prove_qasm
    with pytest.raises(DUnsupported):
        parse_qasm(H3 + 'p(1/2*pi) q[0];\n')
    with pytest.raises(DUnsupported):
        parse_qasm(H3 + 'p(2^3*pi/16) q[0];\n')
    r = prove_qasm(QT(H3 + 'p(1/2*pi) q[0];\n'), reference=QT(H3 + 's q[0];\n'))
    assert r['verdict'] != 'PROVED'
    assert prove_qasm(QT(H3 + 'p(pi/2) q[0];\n'), reference=QT(H3 + 's q[0];\n'))['verdict'] == 'PROVED'
    assert prove_qasm(QT(H2 + 'u1(1/2*pi) q[0];\n'), reference=QT(H2 + 's q[0];\n'))['verdict'] == 'PROVED'
    # gate parameters are angles: g(1) with p(a/2*pi) is pi/2 (Qiskit reads the same)
    assert prove_qasm(QT(H3 + 'gate g(a) r { p(a/2*pi) r; }\ng(1) q[0];\n'), reference=QT(H3 + 's q[0];\n'))['verdict'] == 'PROVED'
