# SPDX-License-Identifier: Apache-2.0
"""V22: operator-norm block bounds (blockcert.distance_bound) and lower bounds with projections / cuts (rot.lowerq).
Every bound is compared with the true distance (numpy on small sizes; exact closed forms where the distance is tiny)."""
import math
import random
from fractions import Fraction

import numpy as np
import pytest

from qoptct.rot import blockcert as bc
from qoptct.rot import lowerq as lq
from qoptct.rot import skelwalk as sw

G1 = ['h', 'x', 's', 't', 'sx', 'rz', 'rx', 'ry', 'u', 'p']


def _rnd(rng, qs, k):
    out = []
    for _ in range(k):
        if rng.random() < 0.3:
            out.append(('cx', tuple(rng.sample(qs, 2)), ()))
        else:
            g = rng.choice(G1)
            out.append((g, (rng.choice(qs),), tuple(rng.uniform(-4, 4) for _ in range(bc.NPARAM.get(g, 0)))))
    return out


def _mat(lst, qs):
    M, _ = bc.gates_matrix(lst, qs)
    return np.array([[complex(e[0] / bc.ONE, e[1] / bc.ONE) for e in row] for row in M])


def _true(U, V):
    ev = np.linalg.eigvals(U @ V.conj().T)
    th = np.sort(np.angle(ev) % (2 * math.pi))
    gaps = np.diff(np.concatenate([th, [th[0] + 2 * math.pi]]))
    return 2 * math.sin((2 * math.pi - gaps.max()) / 4)


def test_pd_int_and_opnorm_exact():
    assert bc._pd_int([[2, 1], [1, 2]])
    assert not bc._pd_int([[1, 2], [2, 1]])
    assert not bc._pd_int([[0, 0], [0, 1]])
    D = [[(3, 0), (0, 0)], [(0, 0), (0, 4)]]
    mu = bc.op_norm2_hi(D)
    assert mu is not None and mu >= 16
    assert bc.op_norm2_hi([[(0, 0)] * 2] * 2) == 0
    # a rank-one 4x4 matrix: ||D||_op = ||D||_F
    v = [(1, 2), (3, -1), (0, 5), (-2, 2)]
    D = [[(a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]) for b in v] for a in v]
    fro2 = sum(x * x + y * y for row in D for x, y in row)
    mu = bc.op_norm2_hi(D)
    assert fro2 <= mu <= fro2 * (1 + 1e-6) + 10


@pytest.mark.parametrize('seed', [1, 2, 3])
def test_distance_bound_operator_norm_tight_and_sound(seed):
    """small analytic differences: bound >= exact truth 2 sin(|theta| / 4) and within 1 % of it (Frobenius was ~1.41x)"""
    import mpmath
    mpmath.mp.dps = 40
    rng = random.Random(seed)
    for _ in range(40):
        qs = (0, 1)
        a = _rnd(rng, list(qs), rng.randint(1, 10))
        th = 10.0 ** -rng.randint(3, 13) * rng.choice([1, -1])
        kind = rng.randint(0, 1)
        b = a + ([('rz', (rng.choice(qs),), (th,))] if kind == 0 else [('cx', (0, 1), ()), ('rz', (1,), (th,)), ('cx', (0, 1), ())])
        bound = bc.distance_bound(bc.gates_matrix(a, qs), bc.gates_matrix(b, qs))
        truth = 2 * mpmath.sin(abs(mpmath.mpf(th)) / 4)
        assert bound >= Fraction(str(mpmath.nstr(truth, 30)))
        assert float(bound) <= float(truth) * 1.01 + 1e-30


def test_distance_bound_random_far():
    rng = random.Random(7)
    for _ in range(60):
        qs = (0, 1)
        a, b = _rnd(rng, list(qs), rng.randint(1, 10)), _rnd(rng, list(qs), rng.randint(1, 10))
        bound = float(bc.distance_bound(bc.gates_matrix(a, qs), bc.gates_matrix(b, qs)))
        assert bound >= _true(_mat(a, qs), _mat(b, qs)) * (1 - 1e-9)
        # 1-qubit (2x2) balls too
        a1 = [g for g in a if len(g[1]) == 1 and g[1][0] == 0]
        b1 = [g for g in b if len(g[1]) == 1 and g[1][0] == 0]
        bnd1 = float(bc.distance_bound(bc.gates_matrix(a1, (0,)), bc.gates_matrix(b1, (0,))))
        assert bnd1 >= _true(_mat(a1, (0,)), _mat(b1, (0,))) * (1 - 1e-9)


def test_distance_bound_never_above_frobenius():
    rng = random.Random(11)
    for _ in range(30):
        qs = (0, 1)
        a = _rnd(rng, list(qs), 6)
        b = a + [('rx', (0,), (1e-7,))]
        A, B = bc.gates_matrix(a, qs), bc.gates_matrix(b, qs)
        op = bc.distance_bound(A, B)
        Uf, Vf = _mat(a, qs), _mat(b, qs)
        c = np.vdot(Vf, Uf)
        c /= abs(c)
        assert float(op) <= np.linalg.norm(Uf - c * Vf) * 1.001 + 1e-25


# ------------------------------------------------------------------------------------------------ lower bounds
def _gl(lst):
    return [(nm, ws, (), tuple(p), '') for nm, ws, p in lst]


def _unitary(n, lst):
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Operator
    qc = QuantumCircuit(n)
    for nm, ws, p in lst:
        getattr(qc, nm)(*p, *ws)
    return Operator(qc).data


def _qftish(n, rng):
    lst = []
    if rng.random() < 0.5:                                           # GHZ prefix (entangling)
        lst.append(('h', (n - 1,), ()))
        lst += [('cx', (j, j - 1), ()) for j in range(n - 1, 0, -1)]
    for j in range(n - 1, -1, -1):
        lst.append(('h', (j,), ()))
        for k in range(j - 1, -1, -1):
            lst.append(('cp', (j, k), (math.pi / 2 ** (j - k) * rng.choice([1, 1, 7.3]),)))
    if rng.random() < 0.5:                                           # inverse part (adder-like): qubits become basis states
        for j in range(n):
            for k in range(j):
                lst.append(('cp', (k, j), (-math.pi / 2 ** (j - k),)))
            lst.append(('h', (j,), ()))
    return lst


@pytest.mark.parametrize('seed', range(6))
def test_joint_lower_below_truth(seed):
    """V' = V with some controlled phases replaced by their 1-qubit part: every lower bound (any input, any valid cut)
    is <= the true operator distance."""
    rng = random.Random(seed)
    n = rng.randint(3, 6)
    lst = _qftish(n, rng)
    cps = [i for i, g in enumerate(lst) if g[0] == 'cp']
    drop = set(rng.sample(cps, min(len(cps), rng.randint(1, 4))))
    lp = []
    for i, g in enumerate(lst):
        if i in drop:
            lam = g[2][0]
            lp += [('p', (g[1][0],), (lam / 2,)), ('p', (g[1][1],), (lam / 2,))]
        else:
            lp.append(g)
    truth = _true(_unitary(n, lst), _unitary(n, lp))
    gu, gv = _gl(lst), _gl(lp)
    k0, k1 = lq.common_prefix_suffix(gu, gv)
    inputs = [tuple([0] * n), tuple([1] * n), tuple(['+'] * n), tuple(['+'] * (n - 1) + [0]),
              tuple(rng.choice([0, 1, '+', '-']) for _ in range(n))]
    got = 0
    for cut in {(0, 0), (k0, 0), (0, k1), (k0, k1), (max(0, k0 - 2), 0)}:
        for bits in inputs:
            lb = lq.joint_lower(n, gu, gv, bits, cut)
            if lb is not None:
                got += 1
                assert float(lb) <= truth + 1e-12, (cut, bits, float(lb), truth)
    assert got > 0


def test_joint_lower_refuses_bad_cut():
    gu = _gl([('h', (0,), ()), ('cp', (0, 1), (0.1,))])
    gv = _gl([('x', (0,), ()), ('cp', (0, 1), (0.1,))])
    assert lq.joint_lower(2, gu, gv, (0, 0), (1, 0)) is None          # first gates differ: no cut
    assert lq.joint_lower(2, gu, gv, (0, 0), (0, 2)) is None


def test_projection_needs_z_future():
    """after cx(0 -> 1) qubit 0 gets an h: a projection of qubit 0 would be wrong, z_last forbids it"""
    lst = [('h', (0,), ()), ('rz', (0,), (0.05,)), ('h', (0,), ()), ('h', (1,), ()), ('cx', (0, 1), ()), ('h', (0,), ())]
    zl = lq.z_last([(g[0], g[1], g[2]) for g in lst], 2)
    assert zl[0] == 5
    lp = [g for g in lst if g[0] != 'rz']
    truth = _true(_unitary(2, lst), _unitary(2, lp))
    for bits in [(0, 0), (1, 0), (0, '+'), ('+', '+')]:
        lb = lq.joint_lower(2, _gl(lst), _gl(lp), bits)
        assert lb is None or float(lb) <= truth + 1e-12


def test_refute_lower_on_dropped_phases():
    """skelwalk.refute_lower (V21 + V22) on a QFT on a GHZ input with tiny phases dropped by hand: positive and sound"""
    rng = random.Random(5)
    n = 6
    lst = []
    lst.append(('h', (n - 1,), ()))
    lst += [('cx', (j, j - 1), ()) for j in range(n - 1, 0, -1)]
    for j in range(n - 1, -1, -1):
        lst.append(('h', (j,), ()))
        for k in range(j - 1, -1, -1):
            lst.append(('cp', (j, k), (math.pi / 2 ** (j - k + 10),)))
    out = []
    for g in lst:
        if g[0] == 'cp' and g[2][0] < 1e-3:
            out += [('p', (g[1][0],), (g[2][0] / 2,)), ('p', (g[1][1],), (g[2][0] / 2,))]
        else:
            out.append(g)
    truth = _true(_unitary(n, lst), _unitary(n, out))
    gi, go = _gl(lst), _gl(out)
    w = sw.walk(n, gi, go, None, 30)
    assert float(w['bound']) >= truth * (1 - 1e-9)
    lo = sw.refute_lower(n, gi, go, w['lossy'], 20)
    if lo is not None:
        assert float(lo['lower']) <= truth + 1e-12
    del rng


@pytest.mark.parametrize('drop_at', [3, 7, 12])
def test_walk_single_dropped_phase_is_tight(drop_at):
    """QFT on 7 qubits, one controlled phase of OUT replaced by its 1-qubit part (canary k106 of V22): the walk must take
    the IN block as the local step (not the smaller OUT phases one by one), so its bound is the truth 2 sin(l/8) up to
    rounding, and the lower bound is positive and <= the truth."""
    n = 7
    lst = []
    for j in range(n - 1, -1, -1):
        lst.append(('h', (j,), ()))
        for k in range(j - 1, -1, -1):
            lst.append(('cp', (j, k), (math.pi / 2 ** (j - k + 8),)))
    cps = [i for i, g in enumerate(lst) if g[0] == 'cp']
    i = cps[drop_at]
    lam = lst[i][2][0]
    out = lst[:i] + [('p', (lst[i][1][0],), (lam / 2,)), ('p', (lst[i][1][1],), (lam / 2,))] + lst[i + 1:]
    truth = _true(_unitary(n, lst), _unitary(n, out))
    assert abs(truth - 2 * math.sin(lam / 8)) < 1e-12
    gi, go = _gl(lst), _gl(out)
    w = sw.walk(n, gi, go, None, 30)
    assert float(w['bound']) >= truth * (1 - 1e-9)
    assert float(w['bound']) <= truth * 1.001
    lo = sw.refute_lower(n, gi, go, w['lossy'], 20)
    assert lo is not None and 0 < float(lo['lower']) <= truth + 1e-12
