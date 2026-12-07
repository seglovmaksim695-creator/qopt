"""Tests of qoptct.rot.qasm (OpenQASM 2/3 and Qiskit input/output with exact angles) and of `qoptct rot fold`."""
import json
import math
import os
import random
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter, ParameterVector
from qiskit.quantum_info import Operator

from qoptct.rot import cli as rotcli
from qoptct.rot.angle import Ang
from qoptct.rot.circuit import expand, to_qiskit
from qoptct.rot.qasm import (Circ, GATES, QasmError, Unsupported, dumps, from_qiskit_circ, loads, prims_to_circ,
                             to_qiskit_circ, _qk_classes)
from qoptct.rot.sympath import prove

ROOT = Path(__file__).resolve().parent.parent
BENCH = Path(os.environ.get('QOPT_R2_BENCH', Path(__file__).resolve().parent / '_mqt_bench_not_shipped'))
PI = math.pi


def _same(A, B, tol=1e-9, exact_phase=False):
    A, B = np.asarray(A), np.asarray(B)
    if A.shape != B.shape:
        return False
    if exact_phase:
        return float(np.max(abs(A - B))) < tol
    k = np.unravel_index(np.argmax(abs(B)), B.shape)
    ph = A[k] / B[k]
    return abs(abs(ph) - 1) < tol and float(np.max(abs(A - ph * B))) < tol


def _bind(qc, rng):
    if not qc.parameters:
        return qc, {}
    env = {p.name: rng.uniform(-3, 3) for p in qc.parameters}
    return qc.assign_parameters({p: env[p.name] for p in qc.parameters}), env


def _strip_meas(qc):
    return qc.remove_final_measurements(inplace=False)


def _op_of_circ(c, env=None):
    qc = to_qiskit_circ(c)
    if qc.parameters:
        qc = qc.assign_parameters({p: env[p.name] for p in qc.parameters})
    return Operator(_strip_meas(qc) if qc.num_clbits else qc).data


# ================================================================================================ gate table
def _rand_gate_args(name, rng):
    npar, nq = GATES[name]
    return [rng.uniform(-4, 4) for _ in range(npar)], nq


def test_expand_matches_qiskit_for_every_gate():
    rng = random.Random(11)
    cls = _qk_classes()
    assert set(cls) == set(GATES)
    for name in sorted(GATES):
        vals, nq = _rand_gate_args(name, rng)
        qc = QuantumCircuit(nq)
        qc.append(cls[name](*vals), list(range(nq)))
        c = from_qiskit_circ(qc, snap=False)
        n, prims = c.prims()
        ref = Operator(qc).data
        got = Operator(to_qiskit(n, prims)).data
        assert _same(got, ref, 1e-10, exact_phase=True), name       # global phase included
        # the qubit order of the arguments matters: permute them
        if nq > 1:
            qs = list(range(nq))[::-1]
            qc2 = QuantumCircuit(nq)
            qc2.append(cls[name](*vals), qs)
            n2, prims2 = from_qiskit_circ(qc2, snap=False).prims()
            assert _same(Operator(to_qiskit(n2, prims2)).data, Operator(qc2).data, 1e-10, True), name


# ================================================================================================ reading
def _ang(text, **kw):
    c = loads('OPENQASM 3.0;\ninclude "stdgates.inc";\ninput float[64] theta;\ninput angle[32] phi;\nqubit[2] q;\n'
              'rz(%s) q[0];\n' % text, **kw)
    return c.gates[0][2][0], c


def test_angle_expressions_are_exact():
    P = lambda p, q=1: Fraction(p, q)
    cases = {
        'pi/4': Ang({'pi': P(1, 4)}), '3*pi/8': Ang({'pi': P(3, 8)}), '-pi': Ang({'pi': P(-1)}),
        'pi*3/8': Ang({'pi': P(3, 8)}), '(pi/2)/2': Ang({'pi': P(1, 4)}), 'π/2': Ang({'pi': P(1, 2)}),
        'tau/4': Ang({'pi': P(1, 2)}), '2**3*pi/16': Ang({'pi': P(1, 2)}),
        'theta': Ang({'p:theta': 1}), '2*theta - 3*pi/4': Ang({'p:theta': 2, 'pi': P(-3, 4)}),
        'theta/3 + phi/6': Ang({'p:theta': P(1, 3), 'p:phi': P(1, 6)}), '-(theta - pi/2)': Ang({'p:theta': -1, 'pi': P(1, 2)}),
        '1.0/3': Ang({'rad': P(1, 3)}), '6/2': Ang({'rad': P(3)}), '0.5': Ang({'rad': P(1, 2)}), '2': Ang({'rad': P(2)}),
        '0': Ang(), 'pi - pi': Ang(), '0.1': Ang({'rad': Fraction(0.1)}),
        'theta*2/4': Ang({'p:theta': P(1, 2)}), '(theta + theta)/2 - theta': Ang(),
    }
    for text, want in cases.items():
        got, _ = _ang(text)
        assert got == want, (text, got, want)
    # OpenQASM 3: ^ is XOR and 1/3 is integer division (FIX1): refused; in OpenQASM 2 both are real arithmetic
    for text in ('2^3*pi/16', '1/3'):
        with pytest.raises(Unsupported):
            _ang(text)


def test_opaque_expressions_and_functions():
    got, c = _ang('theta*phi')
    assert len(got.c) == 1 and list(got.c)[0].startswith('o:') and c.rec.get('n_opaque') == 1
    a2, _ = _ang('phi*theta')
    assert got == a2                       # commutativity is recognised by the canonical form
    got, c = _ang('sin(theta) + pi/4')
    assert len(got.c) == 1 and list(got.c)[0].startswith('o:')       # the whole non-linear expression is one atom
    got, c = _ang('sqrt(2)')                         # function of a number: float, kept exactly, recorded
    assert got == Ang({'rad': Fraction(math.sqrt(2))}) and c.rec['n_func'] == 1


def test_float_literal_snap_and_record():
    got, c = _ang('0.7853981633974483')
    assert got == Ang.pi(Fraction(1, 4)) and c.rec['n_float'] == 1 and c.rec['snapped'][0][0] == 0.7853981633974483
    got, c = _ang('0.7853981633974483', snap=False)
    assert got == Ang({'rad': Fraction(0.7853981633974483)}) and 'n_float' not in c.rec
    got, c = _ang('0.3')                              # not near a dyadic multiple of pi: stays exact
    assert got == Ang({'rad': Fraction(0.3)}) and c.rec.get('n_float', 0) == 0 and c.rec['n_rad'] == 1
    got, c = _ang('theta + 0.7853981633974483')       # the constant part of a mixed expression is read
    assert got == Ang({'p:theta': 1, 'pi': Fraction(1, 4)})
    got, c = _ang('pi/2 + 0.7853981633974483')
    assert got == Ang.pi(Fraction(3, 4))


def _ulps_away(num, den, k):
    """float theta ~ pi*(num/den + k*ulp(x)) where x = num/den: k ulps of x = theta/pi away from pi*num/den."""
    from qoptct.dyadic.circuit import _PI_HP
    x = Fraction(num, den)
    return float((x + k * Fraction(math.ulp(float(x)))) * _PI_HP)


def test_canary_33_ulp_from_pi_over_8_is_not_read_as_pi_over_8():
    t_ok = _ulps_away(1, 8, 31)
    t_bad = _ulps_away(1, 8, 33)
    assert t_ok != t_bad
    a, c = _ang(repr(t_ok))
    assert a == Ang.pi(Fraction(1, 8)) and c.rec['n_float'] == 1       # inside the 32 ulp rule: read, and recorded
    a, c = _ang(repr(t_bad))
    assert a == Ang({'rad': Fraction(t_bad)}) and c.rec.get('n_float', 0) == 0
    a, c = _ang(repr(-t_bad))
    assert a == Ang({'rad': Fraction(-t_bad)})
    # and the prover does not call them equal
    A = 'OPENQASM 3.0;\nqubit[1] q;\nrz(pi/8) q[0];\n'
    B = 'OPENQASM 3.0;\nqubit[1] q;\nrz(%r) q[0];\n' % t_bad
    assert _prove_text(A, B)['verdict'] != 'PROVED'


# ================================================================================================ unsupported / errors
H3 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nbit[2] c;\n'
H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\ncreg c[2];\n'


@pytest.mark.parametrize('text', [
    H3 + 'h q[0];\nc[0] = measure q[0];\nh q[0];\n',                  # mid-circuit measurement
    H2 + 'h q[0];\nmeasure q[0] -> c[0];\nx q[0];\n',
    H3 + 'reset q[0];\n', H2 + 'reset q[0];\n',
    H2 + 'if (c==1) x q[0];\n', H3 + 'if (c[0]) { x q[0]; }\n',
    H3 + 'for int i in [0:1] { h q[i]; }\n', H3 + 'while (true) { h q[0]; }\n',
    H3 + 'foo q[0];\n', H2 + 'opaque foo a;\n',
    H3 + 'delay[10ns] q[0];\n', H3 + 'pow(2) @ x q[0];\n',
    H3 + 'angle[8] a = pi;\nrz(a) q[0];\n', H3 + 'input int n;\n', H3 + 'output float o;\n',
    'OPENQASM 3.0;\ninclude "other.inc";\nqubit q;\n',
    'OPENQASM 4.0;\nqubit q;\n', H3 + 'def f(qubit a) { h a; }\n', H3 + 'box { h q[0]; }\n',
    H3 + 'rz(sinh(1)) q[0];\n', H3 + 'x q[0];\nx = 3;\n',
    H3 + 'qubit[3] r;\nctrl @ rxx(1) r[0], r[1], r[2];\n',
])
def test_unsupported_is_loud(text):
    with pytest.raises(Unsupported):
        loads(text)
    with pytest.raises(Unsupported):
        loads(text, terminal_measure='keep')


@pytest.mark.parametrize('text', [
    'qubit q;\nh q;\n',                                          # no header
    H3 + 'cx q[0];\n', H3 + 'h q[5];\n', H3 + 'h r[0];\n', H3 + 'rz(foo) q[0];\n', H3 + 'rz(1/0) q[0];\n',
    H3 + 'rz(pi q[0];\n', H3 + 'cx q[0], q[0];\n', H3 + 'rz(1,2) q[0];\n', H3 + 'h q[0\n',
    'OPENQASM 3.0;\nqubit[2] q;\nqubit[2] q;\n', H3 + 'gate g a { h a; }\ng q[0], q[1];\n',
])
def test_syntax_errors_are_errors(text):
    with pytest.raises(QasmError):
        loads(text)


def test_final_measurements_kept_and_written():
    t = H2 + 'h q[0];\ncx q[0], q[1];\nmeasure q[0] -> c[0];\nmeasure q[1] -> c[1];\n'
    with pytest.raises(Unsupported):
        loads(t)
    c = loads(t, terminal_measure='keep')
    assert c.measures == [(0, 0), (1, 1)] and c.rec['n_final_measure'] == 2
    for v in (2, 3):
        c2 = loads(dumps(c, v), terminal_measure='keep')
        assert c2.key() == c.key()
    c3 = loads('OPENQASM 3.0;\nqubit[2] q;\nbit[2] c;\nh q[0];\nc = measure q;\n', terminal_measure='keep')
    assert c3.measures == [(0, 0), (1, 1)]


def test_register_broadcast_defs_and_modifiers():
    t = H3 + '''
gate foo(a, b) x, y { rz(a + b/2) x; cx x, y; rx(2*a) y; }
foo(pi/4, 0.5) q[0], q[1];
h q;
cx q[0], q;
'''.replace('cx q[0], q;\n', 'cp(pi/2) q[0], q[1];\n')
    c = loads(t)
    names = [g[0] for g in c.gates]
    assert names == ['rz', 'cx', 'rx', 'h', 'h', 'cp']
    assert c.gates[0][2][0] == Ang({'pi': Fraction(1, 4), 'rad': Fraction(1, 4)})
    c = loads(H3.replace('qubit[2]', 'qubit[3]') + 'ctrl @ x q[0], q[1];\nctrl(2) @ z q[0], q[1], q[2];\n'
              'inv @ s q[0];\ninv @ rz(pi/3) q[1];\nnegctrl @ x q[0], q[1];\nctrl @ p(pi/4) q[0], q[1];\n'
              'ctrl @ gphase(pi/4) q[1];\ngphase(0.5);\n')
    assert [g[0] for g in c.gates] == ['cx', 'ccz', 'sdg', 'rz', 'x', 'cx', 'x', 'cp', 'p']
    assert c.gates[3][2][0] == Ang.pi(Fraction(-1, 3)) and c.gphase == Ang({'rad': Fraction(0.5)})


def test_user_definition_of_a_builtin_name_is_honoured_ours_is_recognised():
    own = H3 + 'gate ryy(theta) a, b { rx(pi/2) a; rx(pi/2) b; cx a, b; rz(theta) b; cx a, b; rx(-pi/2) a; rx(-pi/2) b; }\nryy(0.3) q[0], q[1];\n'
    assert [g[0] for g in loads(own).gates] == ['ryy']
    other = H3 + 'gate ryy(t) a, b { cx a, b; rz(t) b; cx a, b; }\nryy(0.3) q[0], q[1];\n'      # a different meaning
    assert [g[0] for g in loads(other).gates] == ['cx', 'rz', 'cx']


def test_parameters_in_openqasm2_need_the_extension():
    c = loads('OPENQASM 3.0;\ninput float[64] a;\nqubit q;\nrz(a) q;\n')
    with pytest.raises(Unsupported):
        dumps(c, 2)
    t = dumps(c, 2, allow_free_params=True)
    assert loads(t).key() == c.key()


# ================================================================================================ corpus
def _amy_circs():
    from qoptct.qopt_core import load_qc
    out = []
    for f in sorted((ROOT / 'bench_qc').glob('*.qc')):
        names, gates = load_qc(str(f))
        out.append(('amy_' + f.stem, Circ(len(names), [(g, tuple(q), ()) for g, q in gates])))
    return out


def _rand_ang(rng, params):
    kind = rng.choice(['pi', 'pi', 'float', 'param', 'mixed', 'zero'])
    if kind == 'zero':
        return Ang()
    if kind == 'pi':
        return Ang.pi(Fraction(rng.randint(-40, 40), rng.choice([1, 2, 3, 4, 8, 16, 1 << 24])))
    if kind == 'float':
        return Ang({'rad': Fraction(rng.uniform(-6, 6))})
    c = {}
    for _ in range(rng.randint(1, 2)):
        c['p:' + rng.choice(params)] = Fraction(rng.randint(-5, 5) or 1, rng.choice([1, 1, 2, 3]))
    if kind == 'mixed':
        c['pi'] = Fraction(rng.randint(-8, 8), rng.choice([2, 4, 8, 3]))
        if rng.random() < 0.5:
            c['rad'] = Fraction(rng.uniform(-3, 3))
    return Ang(c)


def _own_circs(count=40):
    rng = random.Random(2026)
    out = []
    names = sorted(GATES)
    for i in range(count):
        n = rng.randint(3, 6)
        symbolic = i % 2 == 1
        params = ['theta', 'phi', 'gamma_1'] if symbolic else []
        gates = []
        for _ in range(rng.randint(8, 30)):
            nm = rng.choice(names)
            npar, nq = GATES[nm]
            if nq > n:
                continue
            qs = tuple(rng.sample(range(n), nq))
            angs = tuple(_rand_ang(rng, params) if params else _num_ang(rng) for _ in range(npar))
            gates.append((nm, qs, angs))
        gp = _num_ang(rng) if rng.random() < 0.3 else Ang()
        out.append(('own_%02d%s' % (i, 's' if symbolic else 'n'),
                    Circ(n, gates, gp, {p: ('angle[32]' if p == 'phi' else 'float[64]') for p in params})))
    return out


def _num_ang(rng):
    return (Ang.pi(Fraction(rng.randint(-20, 20), rng.choice([1, 2, 4, 8, 3]))) if rng.random() < 0.6
            else Ang({'rad': Fraction(rng.uniform(-6, 6))}))


def _nophase(c):
    k = c.key()
    return k[:2] + k[3:]


def _mqt_files():
    return sorted((BENCH / 'qasm3').glob('*.qasm')) if BENCH.exists() else []


def test_corpus_size_is_at_least_50():
    assert len(_amy_circs()) + len(_own_circs()) >= 50
    if not BENCH.exists():
        pytest.skip('MQT Bench set not generated (work/R2/gen_bench.py)')
    assert len(_mqt_files()) >= 50, len(_mqt_files())


@pytest.mark.parametrize('name,c', _amy_circs() + _own_circs(), ids=lambda x: x if isinstance(x, str) else '')
def test_roundtrip_generated_circuits(name, c):
    # Circ -> QASM3 -> Circ and Circ -> QASM2 -> Circ are exactly lossless (exact=True prints every rational)
    t3 = dumps(c, 3, exact=True)
    assert loads(t3, snap=False, terminal_measure='keep').key() == c.key(), name
    if not c.params:
        t2 = dumps(c, 2, exact=True)
        assert _nophase(loads(t2, snap=False)) == _nophase(c), name      # OpenQASM 2 cannot carry a global phase
    else:
        t2 = dumps(c, 2, exact=True, allow_free_params=True)
        assert _nophase(loads(t2, snap=False)) == _nophase(c), name
    # second round: text -> Circ -> text is a fixed point
    assert dumps(loads(t3, snap=False), 3, exact=True) == t3
    if c.n <= 8 and not c.params:
        ref = Operator(to_qiskit(*c.prims())).data       # primitive form (tested against Qiskit gate by gate)
        got = _op_of_circ(c)
        assert _same(got, ref, 1e-8, exact_phase=True), name
        t2c = loads(t2, snap=False)
        assert _same(_op_of_circ(t2c, None), ref, 1e-8), name                # QASM2 text: equal up to global phase
        # an independent parser reads what we wrote
        import qiskit.qasm2
        import qiskit.qasm3
        legacy = lambda t: qiskit.qasm2.loads(t, include_path=qiskit.qasm2.LEGACY_INCLUDE_PATH,
                                               custom_instructions=qiskit.qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
        # qiskit_qasm3_import binds the arguments of a user-defined gate with 2+ angles in REVERSED order (found by
        # work/R2/probe_r.py, FAILS.md F2): circuits with our definitions of r / cu3 are not compared with it
        skip3 = any(g[0] in ('r', 'cu3') for g in c.gates)
        for text, load in ((t2, legacy),) + (() if skip3 else ((t3, qiskit.qasm3.loads),)):
            qk = load(text)
            assert _same(Operator(qk).data, ref, 1e-8), (name, 'qiskit parser')


@pytest.mark.parametrize('path', _mqt_files(), ids=lambda p: p.stem)
def test_roundtrip_mqt_bench(path):
    text = path.read_text()
    c = loads(text, terminal_measure='keep')
    # exact fixed point of our own writer; lossless Circ equality for both dialects
    t3 = dumps(c, 3, exact=True)
    c3 = loads(t3, snap=False, terminal_measure='keep')
    assert c3.key() == c.key()
    assert dumps(c3, 3, exact=True) == t3
    t2p = path.parent.parent / 'qasm2' / path.name
    if not c.params:
        c2 = loads(dumps(c, 2, exact=True), snap=False, terminal_measure='keep')
        assert _nophase(c2) == _nophase(c)
    if t2p.exists():           # the same circuit exported by Qiskit as OpenQASM 2: the same operator, PROVED from the two readings
        d2 = loads(t2p.read_text(), terminal_measure='keep')
        assert d2.n == c.n and d2.measures == c.measures
        n, p3 = c.prims()
        _, p2 = d2.prims()
        assert prove(n, p2, p3, 60.0)['verdict'] == 'PROVED', 'QASM2 and QASM3 exports of one circuit, read exactly'
    if c.n <= 10:
        import qiskit.qasm3
        rng = random.Random(7)
        qk = _strip_meas(qiskit.qasm3.loads(text))
        qk, env = _bind(qk, rng)
        ours = to_qiskit_circ(c)
        ours = _strip_meas(ours)
        if ours.parameters:
            ours = ours.assign_parameters({p: env[p.name] for p in ours.parameters})
        assert _same(Operator(ours).data, Operator(qk).data, 1e-8), 'ours vs the independent parser (original file)'
        wr = to_qiskit_circ(c3)
        wr = _strip_meas(wr)
        if wr.parameters:
            wr = wr.assign_parameters({p: env[p.name] for p in wr.parameters})
        assert _same(Operator(wr).data, Operator(qk).data, 1e-8), 'written vs original'
        # and our written text read by Qiskit's parser
        qw = _strip_meas(qiskit.qasm3.loads(t3))
        if qw.parameters:
            qw = qw.assign_parameters({p: env[p.name] for p in qw.parameters})
        assert _same(Operator(qw).data, Operator(qk).data, 1e-8), 'our text read by qiskit'


# ================================================================================================ Qiskit
def test_qiskit_roundtrip_with_parameters():
    a, b = Parameter('a'), Parameter('b')
    v = ParameterVector('v', 2)
    qc = QuantumCircuit(3)
    qc.h(0); qc.rz(a, 0); qc.rx(2 * a + math.pi / 4, 1); qc.cp(b - math.pi / 8, 0, 1); qc.rzz(0.3, 1, 2)
    qc.u(0.1, a, math.pi / 2, 2); qc.ry(v[0] * 0.5, 2); qc.rz(v[1] + a, 0); qc.ccx(0, 1, 2); qc.swap(0, 2)
    qc.sx(1); qc.crz(3 * b, 2, 0); qc.rxx(a, 0, 1); qc.ryy(-b, 1, 2); qc.global_phase = a / 4
    c = from_qiskit_circ(qc)
    assert set(c.params) == {'a', 'b', 'v[0]', 'v[1]'}
    assert c.gates[1][2][0] == Ang({'p:a': 1}) and c.gates[2][2][0] == Ang({'p:a': 2, 'pi': Fraction(1, 4)})
    back = to_qiskit_circ(c)
    rng = random.Random(5)
    env = {p.name: rng.uniform(-3, 3) for p in qc.parameters}
    bind = lambda q: q.assign_parameters({p: env[p.name] for p in q.parameters})
    assert _same(Operator(bind(back)).data, Operator(bind(qc)).data, 1e-9, exact_phase=True)
    again = from_qiskit_circ(back)
    assert again.key() == c.key()
    # text: QASM3 written from the Qiskit circuit, sanitised names
    t = dumps(c, 3)
    c3 = loads(t)
    assert c3.n == c.n and [g[:2] for g in c3.gates] == [g[:2] for g in c.gates]


def test_exact_writing_of_sums_of_floats():
    # a sum of two floats is not a float, its numerator exceeds 2**53: exact=True must still be read back exactly
    r = Fraction(0.1) + Fraction(0.2)
    assert Fraction(float(r)) != r
    for a in (Ang({'rad': r}), Ang({'rad': -r, 'p:alpha': Fraction(1, 3), 'pi': Fraction(-5, 7)}), Ang({'rad': Fraction(1, 3)})):
        c = Circ(1, [('rz', (0,), (a,))], params={'alpha': 'float[64]'} if 'p:alpha' in a.c else {})
        for v in (2, 3):
            t = dumps(c, v, exact=True, allow_free_params=True)
            assert loads(t, snap=False).key() == c.key(), (v, t)
    w = {}
    dumps(Circ(1, [('rz', (0,), (Ang({'rad': r}),))]), 3, wrec=w)               # inexact rendering is reported
    assert w['render_err'] == abs(Fraction(float(r)) - r) and w['n_rendered'] == 1


def test_qiskit_output_reports_inexact_terms():
    c = loads('OPENQASM 3.0;\ninput float[64] a;\nqubit q;\nrz(a/3 + pi/3) q;\nrz(a/4 + pi/8) q;\n')
    w = {}
    to_qiskit_circ(c, wrec=w)
    assert w['inexact_terms'] == 2                      # a/3 (not a float) and pi/3 (not dyadic); a/4 and pi/8 are exact


def test_qiskit_unsupported_is_loud():
    qc = QuantumCircuit(2, 2)
    qc.h(0); qc.measure(0, 0); qc.x(0)
    with pytest.raises(Unsupported):
        from_qiskit_circ(qc, terminal_measure='keep')
    qc = QuantumCircuit(1)
    qc.reset(0)
    with pytest.raises(Unsupported):
        from_qiskit_circ(qc)
    qc = QuantumCircuit(2)
    qc.iswap(0, 1); qc.append(QuantumCircuit(1).to_gate(label='mygate'), [0])
    with pytest.raises(Unsupported):
        from_qiskit_circ(qc)
    qc = QuantumCircuit(1, 1)
    qc.h(0); qc.measure(0, 0)
    with pytest.raises(Unsupported):
        from_qiskit_circ(qc)
    assert from_qiskit_circ(qc, terminal_measure='keep').measures == [(0, 0)]


def test_qiskit_float_angle_reading_is_recorded():
    qc = QuantumCircuit(1)
    qc.rz(math.pi / 8, 0); qc.rz(0.3, 0); qc.rz(math.pi / 3, 0)
    c = from_qiskit_circ(qc)
    assert c.gates[0][2][0] == Ang.pi(Fraction(1, 8)) and c.rec['n_float'] == 1
    assert c.gates[1][2][0] == Ang({'rad': Fraction(0.3)}) and c.rec['n_rad'] == 2     # 0.3 and pi/3 stay exact floats
    c = from_qiskit_circ(qc, snap=False)
    assert c.gates[0][2][0] == Ang({'rad': Fraction(math.pi / 8)})


# ================================================================================================ canaries (input side)
def _prove_text(a, b, budget=30.0):
    ca, cb = loads(a, terminal_measure='keep'), loads(b, terminal_measure='keep')
    assert ca.n == cb.n
    n, pa = ca.prims()
    _, pb = cb.prims()
    return prove(n, pb, pa, budget)


BASE = '''OPENQASM 3.0;
include "stdgates.inc";
input float[64] theta;
input float[64] phi;
qubit[3] q;
h q[0];
cx q[0], q[1];
rz(2*theta + pi/4) q[1];
cx q[1], q[2];
rz(phi) q[2];
cp(theta - pi/8) q[0], q[2];
h q[1];
rz(0.3) q[1];
'''


def _mut(old, new):
    assert old in BASE
    return BASE.replace(old, new, 1)


def test_positive_controls_are_proved():
    assert _prove_text(BASE, BASE)['verdict'] == 'PROVED'
    assert _prove_text(BASE, _mut('rz(2*theta + pi/4)', 'rz(pi/4 + theta + theta)'))['verdict'] == 'PROVED'
    assert _prove_text(BASE, _mut('rz(2*theta + pi/4) q[1];', 'rz(2*theta) q[1];\nrz(pi/4) q[1];'))['verdict'] == 'PROVED'
    # global phase only
    assert _prove_text(BASE, BASE + 'gphase(0.7);\n')['verdict'] == 'PROVED'


@pytest.mark.parametrize('old,new', [
    ('rz(2*theta + pi/4)', 'rz(theta + pi/4)'),                    # 2 theta -> theta
    ('rz(2*theta + pi/4)', 'rz(2*theta + pi/4 + pi/1048576)'),     # tiny dyadic change (pi / 2^20)
    ('rz(2*theta + pi/4)', 'rz(2*theta + pi/4 + 1e-12)'),
    ('rz(2*theta + pi/4)', 'rz(-2*theta - pi/4)'),                 # sign
    ('rz(phi) q[2]', 'rz(theta) q[2]'),                            # parameters swapped
    ('rz(phi) q[2]', 'rz(phi) q[1]'),                              # other qubit
    ('cp(theta - pi/8)', 'cp(theta - pi/4)'),
    ('h q[1];\nrz(0.3)', 'h q[2];\nrz(0.3)'),                      # H moved to another wire
    ('cx q[1], q[2];', 'cx q[2], q[1];'),
    ('rz(0.3)', 'rz(0.30000000000000004)'),                        # one ulp of a float literal
])
def test_input_canaries_are_not_proved(old, new):
    bad = _mut(old, new)
    r = _prove_text(BASE, bad)
    assert r['verdict'] != 'PROVED', (old, new, r)
    rng = random.Random(3)
    ca, cb = loads(BASE), loads(bad)
    env = {'theta': rng.uniform(-3, 3), 'phi': rng.uniform(-3, 3)}
    assert ca.key() != cb.key()
    if new not in ('rz(0.30000000000000004)', 'rz(2*theta + pi/4 + 1e-12)'):     # (those two are below float noise)
        assert not _same(_op_of_circ(ca, env), _op_of_circ(cb, env), 1e-12), 'the canary really differs'


def test_h_moved_past_cx_is_not_proved():
    a = 'OPENQASM 3.0;\nqubit[2] q;\nh q[0];\ncx q[0], q[1];\nrz(0.1) q[1];\n'
    b = 'OPENQASM 3.0;\nqubit[2] q;\ncx q[0], q[1];\nh q[0];\nrz(0.1) q[1];\n'
    assert _prove_text(a, b)['verdict'] != 'PROVED'


# ================================================================================================ CLI
FOLD_IN = '''OPENQASM 3.0;
include "stdgates.inc";
input float[64] theta;
qubit[3] q;
cx q[0], q[1];
rz(theta) q[1];
cx q[0], q[1];
cx q[0], q[1];
rz(0.3) q[1];
cx q[0], q[1];
rz(pi/4) q[2];
t q[2];
rz(-pi/2) q[2];
h q[0];
rx(2*theta) q[0];
'''


def test_cli_fold_proves_and_writes(tmp_path):
    src, dst, rep = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    src.write_text(FOLD_IN)
    code = rotcli.main(['fold', str(src), '-o', str(dst), '--report', str(rep)])
    assert code == 0
    r = json.loads(rep.read_text())
    assert r['status'] == 'PROVED' and r['proof']['method'] in ('aligned', 'miter-max', 'miter-min')
    assert r['after']['ph'] < r['before']['ph'] and r['before']['t_like'] > r['after']['t_like']
    assert r['reading']['qasm_version'] == 3 and r['parameters'] == ['theta']
    cin, cout = loads(FOLD_IN), loads(dst.read_text())
    env = {'theta': 0.77}
    assert _same(_op_of_circ(cout, env), _op_of_circ(cin, env), 1e-9)
    assert _same(_op_of_circ(cout, {'theta': -2.1}), _op_of_circ(cin, {'theta': -2.1}), 1e-9)


def test_cli_fold_qasm2_and_final_measurements(tmp_path):
    t = H2 + 'h q[0];\nrz(0.25) q[1];\ncx q[0], q[1];\nrz(0.5) q[1];\ncx q[0], q[1];\nrz(pi/3) q[1];\nrz(pi/3) q[1];\n' \
        'measure q[0] -> c[0];\nmeasure q[1] -> c[1];\n'
    src, dst = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    src.write_text(t)
    assert rotcli.main(['fold', str(src), '-o', str(dst)]) == 0
    out = dst.read_text()
    assert out.startswith('OPENQASM 2.0;') and 'measure q[0] -> c[0];' in out
    cin, cout = loads(t, terminal_measure='keep'), loads(out, terminal_measure='keep')
    assert cin.measures == cout.measures
    cin.measures, cout.measures, cin.ncl, cout.ncl = [], [], 0, 0
    assert _same(_op_of_circ(cout), _op_of_circ(cin), 1e-9)       # equal up to the global phase (dropped in QASM 2)


def test_cli_not_proved_returns_the_input(tmp_path, monkeypatch):
    src, dst, rep = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    src.write_text(FOLD_IN)
    monkeypatch.setattr(rotcli, 'prove', lambda *a, **k: dict(verdict='UNKNOWN', tried=[('x', 'forced')]))
    code = rotcli.main(['fold', str(src), '-o', str(dst), '--report', str(rep)])
    assert code == 2 and dst.read_text() == FOLD_IN
    r = json.loads(rep.read_text())
    assert r['status'] == 'NOT_PROVED' and 'INPUT' in r['note']


def test_cli_unsupported_input_exit_3(tmp_path, capsys):
    src, dst = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    src.write_text(H3 + 'h q[0];\nc[0] = measure q[0];\nh q[0];\n')
    assert rotcli.main(['fold', str(src), '-o', str(dst)]) == 3
    assert not dst.exists() and 'Unsupported' in capsys.readouterr().err
    assert rotcli.main(['fold', str(tmp_path / 'missing.qasm'), '-o', str(dst)]) == 3


def test_cli_through_qoptct_entry_point(tmp_path):
    src, dst = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    src.write_text(FOLD_IN)
    p = subprocess.run([sys.executable, '-m', 'qoptct.qopt_core', 'rot', 'fold', str(src), '-o', str(dst)],
                       capture_output=True, text=True, cwd=str(ROOT), timeout=300)
    assert p.returncode == 0, p.stderr
    assert 'PROVED' in p.stdout and dst.exists()


@pytest.mark.parametrize('path', _mqt_files()[:30:2], ids=lambda p: p.stem)
def test_cli_fold_on_bench_files(path, tmp_path):
    dst, rep = tmp_path / 'o.qasm', tmp_path / 'r.json'
    code = rotcli.main(['fold', str(path), '-o', str(dst), '--report', str(rep), '--budget', '60'])
    r = json.loads(rep.read_text()) if rep.exists() else {}
    assert code in (0, 2, 3)
    if code == 0:
        assert r['status'] == 'PROVED'
    elif code == 2:
        assert dst.read_text() == path.read_text()
