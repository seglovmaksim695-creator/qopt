# SPDX-License-Identifier: Apache-2.0
"""R5: rigorous arithmetic, exact Clifford+T word matrices, the PROVED-WITHIN-EPS status (rot check) and the
Clifford+T synthesis (rot synth), with canaries: wrong twin, word of another angle, budget exceeded, and a
tampered (too small) bound term caught by the dense comparison."""
import math
import random
from fractions import Fraction

import mpmath
import numpy as np
import pytest

from qoptct.rot import epsilon as E
from qoptct.rot import rigorous as R
from qoptct.rot import synth as S
from qoptct.rot.angle import Ang
from qoptct.rot.zomega import WORD_GATES, word_distance_upper, word_matrix

HDR = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[%d];\n'


def mp(q):
    return mpmath.mpf(q.numerator) / q.denominator


def dense(text):
    from qiskit import qasm2
    from qiskit.quantum_info import Operator
    return Operator(qasm2.loads(text, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)).data


def dist(A, B):
    """numerical min_phi ||A - e^{i phi} B||_op for unitaries (smallest arc of the eigenvalues of B^dag A)"""
    a = np.sort(np.angle(np.linalg.eigvals(B.conj().T @ A)))
    gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
    return float(2 * np.sin((2 * np.pi - gaps.max()) / 4))


# ------------------------------------------------------------------------------------------------ rigorous.py
def test_pi_enclosure():
    with mpmath.workprec(2000):
        assert mp(R.PI_LO) < mpmath.pi < mp(R.PI_HI)
    from qoptct.dyadic.circuit import _PI_HP
    assert abs(_PI_HP - R.PI_LO) < Fraction(1, 10 ** 30)


def test_cos_sin_enclosures():
    rng = random.Random(5)
    xs = [Fraction(0), Fraction(-3), Fraction(1, 3), Fraction(10 ** 6, 7)]
    xs += [Fraction(rng.uniform(-50, 50)) for _ in range(30)]
    with mpmath.workprec(1500):
        for x in xs:
            for w in (Fraction(0), Fraction(1, 10 ** 40)):
                (c, s) = R.cos_sin(x, x + w)
                for y in (x, x + w):
                    assert mp(c[0]) <= mpmath.cos(mp(y)) <= mp(c[1])
                    assert mp(s[0]) <= mpmath.sin(mp(y)) <= mp(s[1])
                assert c[1] - c[0] < Fraction(1, 10 ** 30) + 4 * w


def test_sqrt_and_abs_bounds():
    for x in (Fraction(2), Fraction(1, 3), Fraction(10 ** 20 + 1, 7), Fraction(0)):
        lo, hi = R.sqrt_lo(x), R.sqrt_hi(x)
        assert lo * lo <= x <= hi * hi and hi - lo <= Fraction(2, 1 << R.PREC)
    A = Ang({'pi': Fraction(1, 3), 'rad': Fraction(-1)})
    with mpmath.workprec(500):
        assert mp(R.ang_abs_upper(A)) >= abs(mpmath.pi / 3 - 1)
    with pytest.raises(R.NotNumeric):
        R.ang_abs_upper(Ang({'p:x': 1}))
    assert R.fmt_up(Fraction(223, 10 ** 17)) == '2.23e-15'
    assert Fraction(R.fmt_up(Fraction(1, 3))) >= Fraction(1, 3)


# ------------------------------------------------------------------------------------------------ zomega.py
def _word_circ(word):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(1)
    for g in word:
        getattr(qc, g)(0)
    return qc


def _num_matrix(M, k):
    w = np.exp(1j * np.pi / 4)
    return np.array([[sum(c * w ** j for j, c in enumerate(e)) for e in row] for row in M]) / np.sqrt(2) ** k


def test_word_matrix_equals_qiskit_operator():
    from qiskit.quantum_info import Operator
    rng = random.Random(11)
    names = [g for g in WORD_GATES if g != 'id']
    for _ in range(200):
        word = [rng.choice(names) for _ in range(rng.randint(0, 30))]
        M, k = word_matrix(word)
        assert np.allclose(_num_matrix(M, k), Operator(_word_circ(word)).data, atol=1e-9)


def test_word_distance_is_sound_and_tight():
    from qiskit.quantum_info import Operator
    rng = random.Random(12)
    names = [g for g in WORD_GATES if g != 'id']
    for _ in range(150):
        word = [rng.choice(names) for _ in range(rng.randint(0, 20))]
        a = rng.uniform(-7, 7)
        A = Ang({'rad': Fraction(a)})
        U = Operator(_word_circ(word)).data
        d = dist(U, np.diag([1, np.exp(1j * a)]))
        b = float(word_distance_upper(word, A))
        assert d - 1e-12 <= b <= d + 1e-7


def test_word_distance_gridsynth_and_wrong_angle():
    from qiskit.synthesis import gridsynth_rz
    for a in (0.3, -2.1, 1e-3, 3.0):
        word = [i.operation.name for i in gridsynth_rz(a, 1e-10).data]
        assert word_distance_upper(word, Ang({'rad': Fraction(a)})) <= Fraction(1, 10 ** 10)
        # canary: the same word against another angle is far
        assert word_distance_upper(word, Ang({'rad': Fraction(a + 1e-6)})) > Fraction(4, 10 ** 7)


# ------------------------------------------------------------------------------------------------ bound vs dense
def _rand_pair(rng, n, m, delta):
    """(ref text, real text): the same random circuit; in `real` every angle is moved by up to delta"""
    ref, real = [HDR % n], [HDR % n]
    for _ in range(m):
        k = rng.random()
        q = rng.randrange(n)
        if k < 0.25:
            g = 'h q[%d];\n' % q
            ref.append(g)
            real.append(g)
        elif k < 0.5 and n > 1:
            t = rng.choice([x for x in range(n) if x != q])
            g = 'cx q[%d],q[%d];\n' % (q, t)
            ref.append(g)
            real.append(g)
        else:
            name = rng.choice(['rz', 'p', 'rx', 'ry', 'u3', 'crz', 'cp'])
            na = 3 if name == 'u3' else 1
            qs = [q] if name in ('rz', 'p', 'rx', 'ry', 'u3') else [q, (q + 1) % n]
            if len(set(qs)) < len(qs):
                continue
            a = [rng.uniform(-4, 4) for _ in range(na)]
            b = [x + rng.uniform(-delta, delta) for x in a]
            qtxt = ','.join('q[%d]' % x for x in qs)
            ref.append('%s(%s) %s;\n' % (name, ','.join(map(repr, a)), qtxt))
            real.append('%s(%s) %s;\n' % (name, ','.join(map(repr, b)), qtxt))
    return ''.join(ref), ''.join(real)


def _bound(ref, real):
    from qoptct.rot.qasm import loads
    _, p1 = loads(real, snap=False).prims()
    _, p2 = loads(ref, snap=False).prims()
    return E.bound_pairs(E.strip_gph(p1), E.strip_gph(p2))


@pytest.mark.parametrize('n', [1, 2, 3, 8])
def test_bound_is_above_dense_distance_and_tampered_bound_is_caught(n):
    rng = random.Random(100 + n)
    caught = 0
    for it in range(25 if n < 8 else 4):
        ref, real = _rand_pair(rng, n, rng.randint(1, 12 if n < 8 else 40), 1e-5)
        b, terms = _bound(ref, real)
        d = dist(dense(real), dense(ref))
        assert d <= float(b) * (1 + 1e-9) + 1e-14, (d, float(b))
        # canary for the test itself: a bound with one term replaced by a tenth of it must be caught at least
        # sometimes (single-rotation circuits: the bound is tight there)
        if terms:
            tampered = b - terms[0][1] + terms[0][1] / 10
            if d > float(tampered) * (1 + 1e-9) + 1e-14:
                caught += 1
    assert caught > 0


def test_bound_pairs_refuses_structural_differences():
    p = [('h', 0), ('ph', (0,), Ang({'rad': 1}))]
    with pytest.raises(E.TwinMismatch):
        E.bound_pairs(p, [('h', 1), ('ph', (0,), Ang({'rad': 1}))])
    with pytest.raises(E.TwinMismatch):
        E.bound_pairs(p, [('h', 0), ('ph', (1,), Ang({'rad': 1}))])
    with pytest.raises(E.TwinMismatch):
        E.bound_pairs(p, [('h', 0), ('ph', (0,), Ang({'p:x': 1}))])
    with pytest.raises(E.TwinMismatch):
        E.bound_pairs(p, p[:1])


# ------------------------------------------------------------------------------------------------ rot check
def _o3_like():
    """reference with rz(theta) h ...; 'foreign' output with angles computed in floats (theta + pi/2, a + b)"""
    ref = HDR % 2 + ('rz(0.3) q[0];\nrz(pi/2) q[0];\nh q[0];\ncx q[0],q[1];\nrz(0.7) q[1];\nrz(0.2) q[1];\n'
                     'rz(-1.25) q[0];\n')
    real = HDR % 2 + ('rz(%r) q[0];\nh q[0];\ncx q[0],q[1];\nrz(%r) q[1];\nrz(%r) q[0];\n'
                      % (0.3 + math.pi / 2, 0.7 + 0.2, -1.25 - math.pi / 4 + math.pi / 4))
    return ref, real


def test_check_foreign_float_output_proved_within_eps():
    ref, real = _o3_like()
    r = E.check_texts(ref, real, '1e-14', 30)
    assert r['status'] == E.STATUS_EPS, r.get('why')
    assert Fraction(r['bound']['total']) <= Fraction('1e-14')
    assert r['twin']['n_not_snapped'] == 0
    assert dist(dense(real), dense(ref)) <= float(Fraction(r["bound"]["total"])) + 1e-14


def test_check_exact_equal_is_proved():
    ref = HDR % 1 + 'h q[0];\nt q[0];\nh q[0];\n'
    r = E.check_texts(ref, ref, '1e-14', 30)
    assert r['status'] == 'PROVED'


def test_canary_wrong_twin_is_not_proved():
    ref, real = _o3_like()
    bad = real.replace('rz(%r) q[1]' % (0.7 + 0.2), 'rz(%r) q[1]' % (0.7 + 0.2 + 1e-9))
    # 1e-9 is far more than 64 ulp: not snapped; the twin keeps the float, the exact provers fail, the Pauli-frame
    # prover finds the same rotations and bounds the angle difference honestly (>= the dense distance 5e-10)
    r = E.check_texts(ref, bad, '1e-14', 30)
    assert r['status'] == 'NOT_PROVED'
    r = E.check_texts(ref, bad, '1e-6', 30)
    assert r['status'] == E.STATUS_EPS and r['proof']['method'] == 'pauli-frame+angle-bound'
    assert dist(dense(bad), dense(ref)) <= float(Fraction(r['bound']['total'])) * (1 + 1e-9) + 1e-14
    # an EXACT proof is never claimed for it
    r2 = E.prove_twin(2, *[__import__('qoptct.rot.qasm', fromlist=['loads']).loads(t, snap=False).prims()[1]
                           for t in (bad, ref)], budget=10, with_bound=False)
    assert r2['verdict'] != 'PROVED'
    # with a huge snap tolerance the twin is the right one and proved, but the bound is honest (>= 5e-10)
    r = E.check_texts(ref, bad, '1e-14', 30, ulps=10 ** 9)
    assert r['status'] == 'NOT_PROVED' and 'exceeds eps' in r['why']
    r = E.check_texts(ref, bad, '1e-8', 30, ulps=10 ** 9)
    assert r['status'] == E.STATUS_EPS
    assert dist(dense(bad), dense(ref)) <= float(Fraction(r["bound"]["total"])) * (1 + 1e-9) + 1e-14  # float noise of the dense check


def test_canary_twin_with_wrong_angle_from_snapper(monkeypatch):
    """a snapper that returns a wrong exact angle (off by pi/2^20) must never give PROVED-WITHIN-EPS at 1e-14"""
    ref, real = _o3_like()
    orig = E.snap_value

    def wrong(x, pool, ulps=64):
        s = orig(x, pool, ulps)
        return None if s is None else (s[0] + Ang.pi(Fraction(1, 1 << 20)), s[1], s[2])
    monkeypatch.setattr(E, 'snap_value', wrong)
    r = E.check_texts(ref, real, '1e-14', 30)
    assert r['status'] == 'NOT_PROVED'


def test_canary_budget_exceeded():
    ref, real = _o3_like()
    r = E.check_texts(ref, real, '1e-30', 30)
    assert r['status'] == 'NOT_PROVED' and 'exceeds eps' in r['why']


def test_check_reference_reading_cost_is_counted():
    ref = HDR % 1 + 'rz(%r) q[0];\nh q[0];\nrz(0.5) q[0];\n' % (math.pi / 4)   # float pi/4 read as pi/4
    real = HDR % 1 + 'rz(pi/4) q[0];\nh q[0];\nrz(0.5) q[0];\n'
    r = E.check_texts(ref, real, '1e-14', 30)
    assert r['status'] == E.STATUS_EPS
    assert Fraction(r['bound']['total']) > 0 and r['bound']['reference_reading'] != '0'


# ------------------------------------------------------------------------------------------------ rot synth
SRC = HDR % 3 + ('rz(0.3) q[0];\nrz(pi/2) q[0];\nh q[0];\ncx q[0],q[1];\nrz(0.7) q[1];\nrz(0.2) q[1];\n'
                 'cp(0.4) q[0],q[1];\nt q[1];\nccx q[0],q[1],q[2];\nry(-1.1) q[2];\n')


@pytest.mark.parametrize('eps', ['1e-6', '1e-10'])
def test_synth_is_clifford_t_and_within_eps(eps):
    out, rep = S.synth_text(SRC, eps)
    assert out is not None and rep['status'] == E.STATUS_EPS, rep.get('why')
    assert Fraction(rep['bound']['total']) <= Fraction(eps)
    from qoptct.rot.qasm import loads
    c = loads(out, snap=False)
    assert all(not angs and name in S.ALLOWED_OUT for name, _, angs in c.gates)
    assert rep['t_count'] == sum(1 for g in c.gates if g[0] in ('t', 'tdg'))
    d = dist(dense(out), dense(SRC))
    assert d <= float(Fraction(rep['bound']['total'])) * (1 + 1e-6) + 1e-14


def test_canary_word_of_another_angle_is_rejected(monkeypatch):
    from qiskit.synthesis import gridsynth_rz

    def other(A, e, tries=4):
        w = [i.operation.name for i in gridsynth_rz(A.value() + 1e-3, 1e-10).data]
        return w, Fraction(0)          # lies about its bound
    monkeypatch.setattr(S, 'synth_word', other)
    out, rep = S.synth_text(SRC, '1e-6')
    assert out is None and rep['status'] == 'NOT_PROVED' and 'exceeds eps' in rep['why']


def test_canary_synth_budget_and_certificate_tampering():
    out, rep = S.synth_text(SRC, '1e-6')
    cert = S.cert_from_json(rep['certificate'])
    assert S.verify_synth(SRC, out, cert, '1e-6')['status'] == E.STATUS_EPS
    # budget exceeded
    assert S.verify_synth(SRC, out, cert, '1e-9')['status'] == 'NOT_PROVED'
    # a certificate naming another angle: twin not proved (or bound too big)
    s, e, q, A = cert[0]
    bad = [(s, e, q, A + Ang.pi(Fraction(1, 1 << 10)))] + cert[1:]
    assert S.verify_synth(SRC, out, bad, '1e-6')['status'] == 'NOT_PROVED'
    # a segment dropped: the word stays in the twin, the twin is not the input
    assert S.verify_synth(SRC, out, cert[1:], '1e-6')['status'] == 'NOT_PROVED'
    # overlapping / out of range segments
    assert S.verify_synth(SRC, out, cert + [cert[0]], '1e-6')['status'] == 'NOT_PROVED'
    assert S.verify_synth(SRC, out, [(0, 10 ** 6, 0, A)], '1e-6')['status'] == 'NOT_PROVED'
    # an output with an arbitrary rotation is not Clifford+T
    r = S.verify_synth(SRC, out.replace('t q[1];', 'rz(0.1) q[1];', 1), cert, '1e-6')
    assert r['status'] == 'NOT_PROVED'


def test_synth_refuses_parameters():
    from qoptct.rot.circuit import Unsupported
    src = 'OPENQASM 3.0;\ninclude "stdgates.inc";\ninput float[64] th;\nqubit[1] q;\nrz(th) q[0];\n'
    with pytest.raises(Unsupported):
        S.synth_text(src, '1e-6')


def test_cli_check_and_synth(tmp_path):
    from qoptct.rot.cli import main
    ref, real = _o3_like()
    a, b = tmp_path / 'a.qasm', tmp_path / 'b.qasm'
    a.write_text(ref)
    b.write_text(real)
    assert main(['check', str(a), str(b), '--eps', '1e-14']) == 0
    assert main(['check', str(a), str(b), '--eps', '1e-30']) == 2
    i, o = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    i.write_text(SRC)
    assert main(['synth', str(i), '-o', str(o), '--eps', '1e-8', '--report', str(tmp_path / 'r.json')]) == 0
    assert 'rz' not in o.read_text()
    assert main(['synth', str(i), '-o', str(o), '--eps', '1e-40']) == 2       # gridsynth cannot reach it
    assert o.read_text() == SRC


def test_check_periodic_angles_cost_nothing_extra():
    """a float near 2 pi - pi/128 in the reference is read as an angle reduced mod 4 pi: the bound subtracts the
    multiple of 2 pi exactly (exp(i d) is periodic) instead of paying 2 pi"""
    x = 2 * math.pi - math.pi / 128
    ref = HDR % 2 + 'h q[0];\nrz(%r) q[0];\ncx q[0],q[1];\nrz(0.25) q[1];\n' % x
    real = HDR % 2 + 'h q[0];\nrz(-pi/128) q[0];\ncx q[0],q[1];\nrz(0.25) q[1];\n'
    r = E.check_texts(ref, real, '1e-14', 30)
    assert r['status'] == E.STATUS_EPS, r
    assert Fraction(r['bound']['total']) < Fraction('1e-15')


def test_check_rewritten_skeleton_proved_by_pauli_frame():
    """Qiskit-O3-like rewrite of a run: sdg h sdg rz(a) sdg h sdg  ->  h rz(a + float shift) h  (another H skeleton,
    symbolic radian angle): the twin is proved by the Pauli-frame normal form"""
    from qiskit import qasm2, transpile
    a = 0.9272952180016122
    ref = HDR % 2 + ('h q[1];\ncx q[1],q[0];\nsdg q[0];\nh q[0];\nsdg q[0];\nrz(%r) q[0];\nsdg q[0];\nh q[0];\n'
                     'sdg q[0];\ncx q[0],q[1];\nrz(%r) q[1];\n' % (a, -a / 3))
    qc = qasm2.loads(ref, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    o3 = transpile(qc, basis_gates=['cx', 'h', 'x', 'z', 's', 'sdg', 't', 'tdg', 'rz'], optimization_level=3,
                   seed_transpiler=0)
    real = qasm2.dumps(o3)
    r = E.check_texts(ref, real, '1e-14', 30)
    assert dist(dense(real), dense(ref)) < 1e-12
    assert r['status'] in ('PROVED', E.STATUS_EPS), r.get('why')


# ---- FIX5 (AUD5 H1): the reading difference "our exact reading vs Qiskit float" is part of the bound ----------------
_H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[1];\n'


def test_reader_discrepancy_is_added_pi_multiple():
    """`h; rz(pi*100000)` vs `h`: Qiskit's float reading is 1.7e-11 away; the old answer was PROVED (exact) at eps 1e-12."""
    from qoptct.rot.epsilon import check_texts
    ref, real = _H2 + 'h q[0];\nrz(pi*100000) q[0];\n', _H2 + 'h q[0];\n'
    r = check_texts(ref, real, '1e-12')
    assert r['status'] == 'NOT_PROVED' and r['reader_discrepancy'] > 1e-12
    r = check_texts(ref, real, '1e-9')
    assert r['status'] == 'PROVED-WITHIN-EPS' and r['reader_discrepancy'] > 0   # never plain PROVED


def test_reader_discrepancy_zero_still_proved():
    from qoptct.rot.epsilon import check_texts
    t = _H2 + 'h q[0];\nt q[0];\n'
    r = check_texts(t, t, '1e-12')
    assert r['status'] == 'PROVED' and r['reader_discrepancy'] == 0
    # a float literal of pi/4 is never exactly the angle pi/4 for Qiskit: the status is WITHIN-EPS with a ~1e-16 bound
    t = _H2 + 'h q[0];\nrz(pi/4) q[0];\n'
    r = check_texts(t, t, '1e-12')
    assert r['status'] == 'PROVED-WITHIN-EPS' and 0 < r['reader_discrepancy'] < 1e-15


def test_reader_discrepancy_arithmetic_and_synth():
    from qoptct.rot.epsilon import check_texts
    from qoptct.rot.synth import synth_text
    ref = _H2 + 'rz(1000000*0.1-100000) q[0];\n' * 20
    r = check_texts(ref, _H2, '1e-12')
    assert r['status'] != 'PROVED' and r['reader_discrepancy'] > 1e-12 and r['status'] == 'NOT_PROVED'
    out, rep = synth_text(_H2 + 'h q[0];\nrz(1000000*0.1-100000) q[0];\n' * 100, '1e-10')
    assert rep['reader_discrepancy'] > 0 and (out is None or rep['bound']['reader_discrepancy'])
    assert out is None or rep['status'] == 'PROVED-WITHIN-EPS'
