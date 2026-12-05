"""Tests of step 0.10-2: interleaved miter, phase='exact', interpolation, and the canaries of DESIGN_R1 section 8.
Every 'must not be PROVED' case is also checked to really differ (Qiskit Operator)."""
import math
import random
from fractions import Fraction

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.quantum_info import Operator

from qoptct.rot.angle import Ang
from qoptct.rot.circuit import from_qiskit, to_qiskit
from qoptct.rot.fold import fold
from qoptct.rot.interp import degree_bounds, prove_interp, instantiate
from qoptct.rot.miter import prove_miter, schedule, _int_lift
from qoptct.rot.qasm import loads
from qoptct.rot.sympath import prove, prove_aligned, prove_equal_sym

PI = Ang.pi
MODES = [(m, o) for m in ('prop', 'h') for o in ('min', 'max', 'rand')]


# ------------------------------------------------------------------ helpers
def _atoms(prims):
    s = set()
    for p in prims:
        if p[0] in ('ph', 'gph'):
            s |= {a for a in p[-1].atoms() if a.startswith(('p:', 'o:'))}
    return s


def _ops(n, a, b, rng):
    env = {k: rng.uniform(-3, 3) for k in _atoms(a) | _atoms(b)}
    return Operator(to_qiskit(n, a, env)).data, Operator(to_qiskit(n, b, env)).data


def _rel(n, a, b, rng, tries=2):
    """'exact' (equal incl. global phase), 'global' (equal up to a phase only) or 'different', at random values."""
    kind = 'exact'
    for _ in range(tries):
        ua, ub = _ops(n, a, b, rng)
        if np.allclose(ua, ub, rtol=0, atol=1e-9):
            continue
        k = np.unravel_index(np.argmax(abs(ub)), ub.shape)
        ph = ua[k] / ub[k]
        if abs(abs(ph) - 1) < 1e-9 and np.allclose(ua, ph * ub, rtol=0, atol=1e-9):
            kind = 'global'
            continue
        return 'different'
    return kind


def rw_h(q):
    s = ('ph', (q,), PI(Fraction(1, 2)))
    return [s, ('h', q), s, ('h', q), s, ('gph', PI(Fraction(-1, 4)))]


def rw_cx_cz(c, t):
    return [('h', t), ('ph', (c,), PI(Fraction(1, 2))), ('ph', (t,), PI(Fraction(1, 2))),
            ('ph', (c, t), PI(Fraction(-1, 2))), ('h', t)]


def rw_cx_rev(c, t):
    return [('h', c), ('h', t), ('cx', t, c), ('h', c), ('h', t)]


def skeleton_rewrite(prims, seed, p=0.3):
    """Seeded exact rewrite; the number of H gates always changes (the first H or CX is always rewritten)."""
    rng = random.Random(seed)
    out = []
    first = next((i for i, g in enumerate(prims) if g[0] in ('h', 'cx')), None)
    for i, g in enumerate(prims):
        if i == first:
            out += rw_h(g[1]) if g[0] == 'h' else rw_cx_rev(g[1], g[2])
            continue
        r = rng.random()
        if g[0] == 'h' and r < p:
            out += rw_h(g[1])
        elif g[0] == 'cx' and r < p / 2:
            out += rw_cx_cz(g[1], g[2])
        elif g[0] == 'cx' and r < p:
            out += rw_cx_rev(g[1], g[2])
        else:
            out.append(g)
    return out


def random_circuit(n, m, rng, params=()):
    qc = QuantumCircuit(n)
    names1 = ['h', 'x', 's', 't', 'tdg', 'sx', 'rz', 'rx', 'ry', 'p']
    names2 = ['cx', 'cz', 'cp', 'crz', 'rzz', 'swap']
    for _ in range(m):
        if n > 1 and rng.random() < 0.35:
            g = rng.choice(names2)
            a, b = rng.sample(range(n), 2)
            if g in ('cp', 'crz', 'rzz'):
                getattr(qc, g)(_rand_angle(rng, params), a, b)
            else:
                getattr(qc, g)(a, b)
        else:
            g = rng.choice(names1)
            q = rng.randrange(n)
            if g in ('rz', 'rx', 'ry', 'p'):
                getattr(qc, g)(_rand_angle(rng, params), q)
            else:
                getattr(qc, g)(q)
    return qc


def _rand_angle(rng, params):
    r = rng.random()
    if params and r < 0.5:
        return rng.choice([1, 2, -1]) * rng.choice(params) + rng.choice([0, math.pi / 4, 0.3])
    if r < 0.75:
        return rng.choice([1, 3, 5, -1]) * math.pi / rng.choice([2, 4, 8, 16])
    return round(rng.uniform(-3, 3), 3)


# ------------------------------------------------------------------ basics
def test_rewrites_are_identities():
    for a, b in [([('h', 0)], rw_h(0)), ([('cx', 0, 1)], rw_cx_cz(0, 1)), ([('cx', 0, 1)], rw_cx_rev(0, 1))]:
        assert np.allclose(Operator(to_qiskit(2, a)).data, Operator(to_qiskit(2, b)).data, atol=1e-12)


def test_schedule_covers_both_lists_once():
    a = [('h', 0), ('x', 0), ('h', 1), ('cx', 0, 1)]
    b = [('x', 1), ('h', 0), ('h', 0), ('h', 1), ('x', 0), ('x', 0)]
    for mode in ('prop', 'h'):
        s = list(schedule(a, b, mode))
        assert sorted(i for t, i in s if t == 'o') == list(range(len(a)))
        assert sorted(i for t, i in s if t == 'r') == list(range(len(b)))
        # each list in its own order
        assert [i for t, i in s if t == 'o'] == list(range(len(a)))
        assert [i for t, i in s if t == 'r'] == list(range(len(b)))


def test_int_lift_exact():
    # [x xor y xor z] = x + y + z - 2xy - 2xz - 2yz + 4xyz
    L = _int_lift(frozenset([1, 2, 4]), 100)
    assert L == {1: 1, 2: 1, 4: 1, 3: -2, 5: -2, 6: -2, 7: 4}
    assert _int_lift(frozenset([1, 2, 4, 8]), 3) is None


@pytest.mark.parametrize('gate', ['h', 'x', 'cx', 'swap', 'rz', 'rx', 'ry', 'p', 'crz', 'rzz', 'cp', 'sx', 'u'])
def test_single_gate_self_and_input_side(gate):
    a = Parameter('a')
    qc = QuantumCircuit(2)
    args = {'u': (a, 0.3, -a), 'rz': (a,), 'rx': (a,), 'ry': (a,), 'p': (a,), 'crz': (a,), 'rzz': (2 * a,),
            'cp': (a + 0.5,)}.get(gate, ())
    nq = 2 if gate in ('cx', 'swap', 'crz', 'rzz', 'cp') else 1
    getattr(qc, gate)(*args, *range(nq))
    n, pr = from_qiskit(qc)
    for mode, order in MODES:
        assert prove_miter(n, pr, pr, 10, mode=mode, order=order)['verdict'] == 'PROVED', (gate, mode, order)
    # the same gate on the other qubit (or reversed) is never PROVED
    qc2 = QuantumCircuit(2)
    getattr(qc2, gate)(*args, *reversed(range(nq))) if nq == 2 else getattr(qc2, gate)(*args, 1)
    _, pr2 = from_qiskit(qc2)
    rel = _rel(2, pr2, pr, random.Random(1))
    for mode, order in MODES:
        r = prove_miter(n, pr2, pr, 10, mode=mode, order=order)
        if rel == 'different':
            assert r['verdict'] != 'PROVED', (gate, mode, order)


# ------------------------------------------------------------------ F1: rule-order robustness
def _vqe(n, reps, sym=True):
    qc = QuantumCircuit(n)
    k = 0
    for r in range(reps + 1):
        for q in range(n):
            qc.ry(Parameter('t%02d' % k) if sym else 0.1 * k + 0.05, q)
            k += 1
        if r < reps:
            for q in range(n - 1):
                qc.cx(q, q + 1)
    return qc


def test_f1_vqe_self_all_orders():
    """R1 FAILS F1: the reduction miter could not prove vqe against ITSELF in 'min' order.  The interleaved miter
    proves it in every schedule and every rule order."""
    n, pr = from_qiskit(_vqe(5, 3))
    for mode, order in MODES:
        r = prove_miter(n, pr, pr, 30, mode=mode, order=order)
        assert r['verdict'] == 'PROVED', (mode, order, r)
    for seed in range(5):
        assert prove_miter(n, pr, pr, 30, mode='prop', order='rand', seed=seed)['verdict'] == 'PROVED'


def test_miter_proves_skeleton_changes():
    a, b = Parameter('a'), Parameter('b')
    rng = random.Random(7)
    proved = 0
    for s in range(12):
        qc = random_circuit(3, 25, rng, (a, b))
        n, pr = from_qiskit(qc)
        out = skeleton_rewrite(fold(n, pr), s)
        assert _rel(n, out, pr, rng) != 'different'
        r = prove(n, out, pr, 30)
        assert r['verdict'] in ('PROVED', 'UNKNOWN')
        proved += r['verdict'] == 'PROVED'
    assert proved >= 9, proved          # measured 12/12 when written; the test guards against a regression


# ------------------------------------------------------------------ soundness fuzz
@pytest.mark.parametrize('seed', range(6))
def test_fuzz_no_false_proved(seed):
    """Random pairs (equal by rewriting, or mutated): whenever the miter / pipeline says PROVED the operators agree
    (up to the phase for 'global', exactly for 'exact')."""
    from itertools import product
    rng = random.Random(100 + seed)
    a, b = Parameter('a'), Parameter('b')
    for k in range(10):
        n = rng.choice([2, 3, 4])
        qc = random_circuit(n, rng.randint(5, 30), rng, (a, b) if k % 2 else ())
        _, pr = from_qiskit(qc)
        out = skeleton_rewrite(fold(n, pr), k)
        if rng.random() < 0.7:          # mutate one gate
            i = rng.randrange(len(out))
            g = out[i]
            if g[0] == 'ph':
                out[i] = ('ph', g[1], g[2] + rng.choice([PI(Fraction(1, 8)), Ang({'rad': Fraction(1, 100)}), -g[2] - g[2]]))
            elif g[0] == 'cx':
                out[i] = ('cx', g[2], g[1])
            else:
                del out[i]
        rel = _rel(n, out, pr, rng)
        for phase in ('global', 'exact'):
            r = prove(n, out, pr, 20, phase=phase)
            if r['verdict'] == 'PROVED':
                assert rel == 'exact' or (rel == 'global' and phase == 'global'), (seed, k, phase, rel, r)


# ------------------------------------------------------------------ canaries of DESIGN 8
def _base():
    t = Parameter('t')
    qc = QuantumCircuit(3)
    qc.h(0); qc.cx(0, 1); qc.rz(2 * t, 1); qc.cx(1, 2); qc.t(2); qc.rx(0.7, 0); qc.cx(0, 2); qc.rz(t + 0.3, 2)
    qc.h(1); qc.cp(math.pi / 8, 0, 1); qc.h(2)
    return from_qiskit(qc)


def _check_canary(n, bad, ref):
    rel = _rel(n, bad, ref, random.Random(3))
    assert rel == 'different'
    for phase in ('global', 'exact'):
        assert prove(n, bad, ref, 20, phase=phase)['verdict'] != 'PROVED'
    sk = skeleton_rewrite(bad, 1)           # the same damage behind a changed skeleton (miter path)
    assert prove(n, sk, ref, 20)['verdict'] != 'PROVED'


def test_canary_tiny_dyadic_change():
    n, pr = _base()
    i = next(i for i, p in enumerate(pr) if p[0] == 'ph' and p[2].only_pi())
    bad = list(pr); bad[i] = ('ph', pr[i][1], pr[i][2] + PI(Fraction(1, 1 << 20)))
    _check_canary(n, bad, pr)


def test_canary_parameter_coefficient_halved():
    n, pr = _base()
    i = next(i for i, p in enumerate(pr) if p[0] == 'ph' and p[2].c.get('p:t') == 2)
    d = dict(pr[i][2].c); d['p:t'] = Fraction(1)
    bad = list(pr); bad[i] = ('ph', pr[i][1], Ang(d))
    _check_canary(n, bad, pr)


def test_canary_h_moved_past_cx():
    n, pr = _base()
    i = next(i for i, p in enumerate(pr) if p[0] == 'h')
    k = next(k for k in range(i + 1, len(pr)) if pr[k][0] == 'cx' and pr[i][1] in pr[k][1:])
    bad = pr[:i] + pr[i + 1:k + 1] + [pr[i]] + pr[k + 1:]
    _check_canary(n, bad, pr)


def test_canary_global_phase_only():
    n, pr = _base()
    bad = list(pr) + [('gph', PI(Fraction(1, 32)))]
    assert _rel(n, bad, pr, random.Random(4)) == 'global'
    assert prove(n, bad, pr, 20, phase='global')['verdict'] == 'PROVED'
    assert prove(n, bad, pr, 20, phase='exact')['verdict'] != 'PROVED'
    sk = skeleton_rewrite(bad, 2)
    assert prove_aligned(n, sk, pr)['verdict'] != 'PROVED'
    assert prove(n, sk, pr, 20, phase='global')['verdict'] == 'PROVED'
    assert prove(n, sk, pr, 20, phase='exact')['verdict'] != 'PROVED'
    # and the true pair is PROVED with phase='exact'
    assert prove(n, list(pr), pr, 20, phase='exact')['verdict'] == 'PROVED'
    # symbolic global phase: e^{i t} is not 1 for every t
    bad2 = list(pr) + [('gph', Ang({'p:t': 1}))]
    assert prove(n, bad2, pr, 20, phase='global')['verdict'] == 'PROVED'
    assert prove(n, bad2, pr, 20, phase='exact')['verdict'] != 'PROVED'


def test_canary_float_33_ulp_from_pi_8():
    # k units in the last place of theta/pi = 1/8 (the unit of the 32-ulp reading rule of qoptct.dyadic)
    from qoptct.dyadic.circuit import _PI_HP
    far = float((Fraction(1, 8) + 33 * Fraction(math.ulp(0.125))) * _PI_HP)
    near = float((Fraction(1, 8) + 31 * Fraction(math.ulp(0.125))) * _PI_HP)
    assert far != near
    ref = loads('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nh q[0];\ncx q[0],q[1];\nrz(pi/8) q[1];\nh q[1];\n')
    n, rp = ref.prims()
    for val, want in ((far, False), (near, True)):
        c = loads('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nh q[0];\ncx q[0],q[1];\nrz(%r) q[1];\nh q[1];\n'
                  % float(val))
        _, cp = c.prims()
        r = prove(n, cp, rp, 20)
        assert (r['verdict'] == 'PROVED') == want, (val, r)
        if want:
            assert c.rec.get('n_float', 0) >= 1          # the reading is recorded
        sk = skeleton_rewrite(cp, 3)
        assert (prove(n, sk, rp, 20)['verdict'] == 'PROVED') == want


# ------------------------------------------------------------------ interpolation
def test_interp_degree_bound_and_one_point_too_few():
    t = Parameter('t')
    q1 = QuantumCircuit(1); q1.p(t, 0)
    q0 = QuantumCircuit(1)
    n, a = from_qiskit(q1)
    _, b = from_qiskit(q0)
    assert degree_bounds(a, b) == {'p:t': (1, 1)}
    # at t = 0 the instance IS equal: one point alone would be fooled
    inst = prove(n, instantiate(a, {'p:t': Fraction(0)}), instantiate(b, {'p:t': Fraction(0)}), 10, interp=False)
    assert inst['verdict'] == 'PROVED'
    r = prove_interp(n, a, b, 10, points={'p:t': 1})
    assert r['verdict'] == 'UNKNOWN' and 'too few points' in r['why']
    r = prove_interp(n, a, b, 10)
    assert r['verdict'] == 'UNKNOWN' and 'not proved' in r['why']
    assert prove(n, a, b, 10)['verdict'] != 'PROVED'


def test_interp_proves_true_pairs_and_counts_rz_half_angles():
    t, s = Parameter('t'), Parameter('s')
    q1 = QuantumCircuit(2); q1.rx(t, 0); q1.cx(0, 1); q1.rz(s, 1); q1.cx(0, 1)
    q2 = QuantumCircuit(2); q2.h(0); q2.rz(t, 0); q2.h(0); q2.rzz(s, 0, 1)
    n, a = from_qiskit(q1)
    _, b = from_qiskit(q2)
    db = degree_bounds(a, b)
    assert db['p:t'][0] == 2 and db['p:s'][0] == 2        # rz carries t/2 in its global phase
    r = prove_interp(n, a, b, 30)
    assert r['verdict'] == 'PROVED', r
    assert r['points'] == (db['p:t'][1] + 1) * (db['p:s'][1] + 1)
    for pts in ({'p:t': db['p:t'][1], 'p:s': db['p:s'][1] + 1}, {'p:t': db['p:t'][1] + 1, 'p:s': db['p:s'][1]}):
        assert prove_interp(n, a, b, 30, points=pts)['verdict'] == 'UNKNOWN'
    # a wrong pair: 2t -> t
    q3 = QuantumCircuit(2); q3.h(0); q3.rz(t, 0); q3.h(0); q3.rzz(2 * s, 0, 1)
    _, c = from_qiskit(q3)
    assert prove_interp(n, c, a, 30)['verdict'] == 'UNKNOWN'


def test_interp_refuses_opaque():
    t = Parameter('t')
    q1 = QuantumCircuit(1); q1.rz(t * t, 0)
    n, a = from_qiskit(q1)
    assert prove_interp(n, a, a, 10)['verdict'] == 'UNKNOWN'


# ------------------------------------------------------------------ mixed dyadic / non-dyadic multiples of pi
def test_pi_split_unique_and_exact():
    rng = random.Random(9)
    for _ in range(3000):
        r = Fraction(rng.randint(-500, 500), rng.randint(1, 400))
        d, s = PI(r).pi_split()
        assert (d + s - r) % 2 == 0
        assert d.denominator & (d.denominator - 1) == 0 and s.denominator % 2 == 1
        r2 = Fraction(rng.randint(-500, 500), rng.randint(1, 400))
        d2, s2 = PI(r2).pi_split()
        d3, s3 = PI(r + r2).pi_split()
        assert (d + d2 - d3) % 2 == 0 and (s + s2 - s3) % 2 == 0      # additive: the split is canonical


def test_aligned_with_mixed_multiples_of_pi():
    """QASMBench dnn: rz(1.1*pi) merged with T gives 27/20 pi; the reference keeps 11/10 pi (symbolic part) and
    1/4 pi (dyadic part).  The canonical split makes the aligned check see the same phase (was NOT_ALIGNED)."""
    qc = QuantumCircuit(2)
    qc.h(0); qc.rz(1.1 * math.pi, 0); qc.t(0); qc.cx(0, 1); qc.p(math.pi / 3, 1); qc.cx(0, 1); qc.p(math.pi / 6, 1)
    qc.p(-math.pi / 12, 0); qc.h(1)
    n, pr = from_qiskit(qc, snap=False)
    c = loads('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nh q[0];\nrz(1.1*pi) q[0];\nt q[0];\ncx q[0],q[1];\n'
              'p(pi/3) q[1];\ncx q[0],q[1];\np(pi/6) q[1];\np(-pi/12) q[0];\nh q[1];\n')
    n, pr = c.prims()
    out = fold(n, pr)
    assert sum(p[0] == 'ph' for p in out) < sum(p[0] == 'ph' for p in pr)
    assert prove_aligned(n, out, pr)['verdict'] == 'PROVED'
    bad = list(out) + [('ph', (0,), PI(Fraction(2, 3)))]
    assert _rel(n, bad, pr, random.Random(1)) == 'different'
    assert prove(n, bad, pr, 10)['verdict'] != 'PROVED'
