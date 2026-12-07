# SPDX-License-Identifier: Apache-2.0
"""V20: the one-pass Pauli-frame form (pauliframe.frame_stream + _canon + _foata) checked against dense matrices,
like the R5 tests of the original form: the decomposition reproduces U; rewrites are PROVED; mutants never PROVED;
the bound mode stays above the dense distance; Frame.pre on the gate's qubits equals the full recomputation."""
import random

import numpy as np
import pytest

from qoptct.rot import pauliframe as PF
from test_rot_pauliframe import _perturb, dense, dist, eq_phase, mutate, pauli, rand_prims, rewrite, rot_dense


def _check_form(n, prims, F, rots, env):
    U = dense(n, prims, env)
    V = U @ rot_dense(n, rots, env).conj().T          # must be the Clifford C (up to a phase)
    for q in range(n):
        for G, img in (((1 << q, 0, 0), F.X[q]), ((0, 1 << q, 0), F.Z[q])):
            assert np.allclose(V.conj().T @ pauli(n, G) @ V, pauli(n, img), atol=1e-9), prims


@pytest.mark.parametrize('n', [1, 2, 3, 4, 5])
def test_stream_form_reproduces_the_circuit(n):
    rng = random.Random(200 + n)
    for _ in range(80):
        prims = rand_prims(rng, n, rng.randint(0, 30))
        env = {'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)}
        F, rots, err = PF.frame_stream(n, prims)
        assert err == 0
        _check_form(n, prims, F, rots, env)
        rots2, _ = PF._canon(F, rots)
        _check_form(n, prims, F, rots2, env)
        _check_form(n, prims, F, PF._foata(rots2), env)


@pytest.mark.parametrize('n', [2, 3, 5])
def test_pre_on_gate_qubits_equals_full_recomputation(n):
    rng = random.Random(300 + n)
    for _ in range(40):
        A, B = PF.Frame(n), PF.Frame(n)
        for p in rand_prims(rng, n, 30):
            if p[0] in ('h', 'x'):
                A.pre(PF._gate_conj(p[0], (p[1],)), (p[1],))
                B.pre(PF._gate_conj(p[0], (p[1],)))
            elif p[0] in ('cx', 'swap'):
                A.pre(PF._gate_conj(p[0], (p[1], p[2])), (p[1], p[2]))
                B.pre(PF._gate_conj(p[0], (p[1], p[2])))
            assert A.key() == B.key()


@pytest.mark.parametrize('n', [1, 2, 3, 4])
def test_stream_rewrites_proved_and_mutants_never(n):
    rng = random.Random(400 + n)
    proved = rejected = 0
    for _ in range(100):
        a = rand_prims(rng, n, rng.randint(1, 24))
        b = rewrite(rng, n, a)
        r = PF._prove_frame_variant(n, b, a, False, True)
        assert r['verdict'] == 'PROVED', r
        proved += 1
        m = mutate(rng, n, b)
        if m is None:
            continue
        envs = [{'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)} for _ in range(3)]
        if all(eq_phase(dense(n, a, e), dense(n, m, e)) for e in envs):
            continue
        assert PF._prove_frame_variant(n, m, a, False, True)['verdict'] != 'PROVED', m
        for rb in (PF._prove_frame_variant(n, m, a, True, True), PF.prove_frame(n, m, a, with_bound=True)):
            assert rb['verdict'] != 'PROVED', m
            if rb['verdict'] == 'PROVED_UP_TO_BOUND':       # allowed only with a bound above the true distance
                assert all(dist(dense(n, m, e), dense(n, a, e)) <= float(rb['extra_bound']) * (1 + 1e-9) + 1e-12
                           for e in envs), (m, rb)
        rejected += 1
    assert proved == 100 and rejected > 40


@pytest.mark.parametrize('n', [1, 2, 3])
def test_stream_bound_mode_is_above_dense_distance(n):
    rng = random.Random(500 + n)
    seen = 0
    for _ in range(80):
        a = rand_prims(rng, n, rng.randint(1, 15))
        b = _perturb(rng, rewrite(rng, n, a), 3e-11)
        env = {'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)}
        d = dist(dense(n, b, env), dense(n, a, env))
        r = PF._prove_frame_variant(n, b, a, True, True)
        if r['verdict'] == 'PROVED':
            assert d < 1e-12
            continue
        if r['verdict'] == 'UNKNOWN':
            continue
        assert r['verdict'] == 'PROVED_UP_TO_BOUND', r
        assert d <= float(r['extra_bound']) * (1 + 1e-9) + 1e-14, (d, r['extra_bound'])
        assert PF._prove_frame_variant(n, b, a, False, True)['verdict'] != 'PROVED'
        seen += 1
    assert seen > 25


def test_many_qubits_fast():
    """100 qubits, a few thousand phases: the one-pass variant proves a rewrite within seconds."""
    import time
    rng = random.Random(7)
    n = 100
    a = rand_prims(rng, n, 4000)
    b = rewrite(rng, n, a)
    t = time.time()
    r = PF.prove_frame(n, b, a)
    assert r['verdict'] == 'PROVED' and r['method'] == 'pauli-frame' and r['variant'] == '1pass', r
    assert time.time() - t < 120
    m = mutate(rng, n, b)
    assert PF.prove_frame(n, m, a)['verdict'] != 'PROVED'
