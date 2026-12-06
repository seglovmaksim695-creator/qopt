# SPDX-License-Identifier: Apache-2.0
"""R5: the Pauli-frame normal form (qoptct.rot.pauliframe) checked against dense matrices: the decomposition
U = C W and the canonical form reproduce U (up to a global phase); equal circuits after Clifford rewrites are
PROVED; changed circuits (angle, sign, wire, Pauli) are never PROVED."""
import random
from fractions import Fraction

import numpy as np
import pytest

from qoptct.rot import pauliframe as PF
from qoptct.rot.angle import Ang

I2 = np.eye(2)
XM = np.array([[0, 1], [1, 0]])
ZM = np.diag([1, -1])
HM = np.array([[1, 1], [1, -1]]) / np.sqrt(2)


def op1(n, q, m):
    """m on qubit q (qubit q = bit q of the basis index)"""
    out = np.eye(1)
    for k in reversed(range(n)):
        out = np.kron(out, m if k == q else I2)
    return out


def pauli(n, p):
    x, z, e = p
    out = (1j) ** e * np.eye(2 ** n)
    for q in range(n):
        if (x >> q) & 1:
            out = out @ op1(n, q, XM)
    for q in range(n):
        if (z >> q) & 1:
            out = out @ op1(n, q, ZM)
    return out


def dense(n, prims, env):
    U = np.eye(2 ** n, dtype=complex)
    dim = 2 ** n
    for p in prims:
        t = p[0]
        if t == 'h':
            G = op1(n, p[1], HM)
        elif t == 'x':
            G = op1(n, p[1], XM)
        elif t == 'cx':
            G = np.zeros((dim, dim))
            for i in range(dim):
                j = i ^ (1 << p[2]) if (i >> p[1]) & 1 else i
                G[j, i] = 1
        elif t == 'swap':
            G = np.zeros((dim, dim))
            for i in range(dim):
                a, b = (i >> p[1]) & 1, (i >> p[2]) & 1
                j = i & ~(1 << p[1]) & ~(1 << p[2]) | (b << p[1]) | (a << p[2])
                G[j, i] = 1
        elif t == 'ph':
            a = p[2].value(env)
            G = np.diag([np.exp(1j * a) if sum((i >> q) & 1 for q in p[1]) % 2 else 1 for i in range(dim)])
        else:
            continue
        U = G @ U
    return U


def rot_dense(n, rots, env):
    W = np.eye(2 ** n, dtype=complex)
    for P, th in rots:
        Pm = pauli(n, P)
        t = th.value(env)
        W = (np.cos(t) * np.eye(2 ** n) - 1j * np.sin(t) * Pm) @ W
    return W


def eq_phase(A, B):
    k = np.unravel_index(np.argmax(abs(B)), B.shape)
    ph = A[k] / B[k]
    return abs(abs(ph) - 1) < 1e-9 and np.allclose(A, ph * B, atol=1e-9)


ANGS = [Ang.pi(Fraction(k, 8)) for k in range(16)] + [Ang({'p:a': 1}), Ang({'p:b': 1}), Ang({'p:a': -1}),
                                                       Ang({'rad': Fraction(3, 7)}), Ang({'p:a': 1, 'pi': Fraction(1, 2)})]


def rand_prims(rng, n, m):
    out = []
    for _ in range(m):
        k = rng.random()
        if k < 0.3:
            out.append(('h', rng.randrange(n)))
        elif k < 0.4:
            out.append(('x', rng.randrange(n)))
        elif k < 0.6 and n > 1:
            a, b = rng.sample(range(n), 2)
            out.append(('cx', a, b))
        elif k < 0.65 and n > 1:
            a, b = rng.sample(range(n), 2)
            out.append(('swap', a, b))
        else:
            qs = tuple(rng.sample(range(n), rng.randint(1, min(n, 3))))
            out.append(('ph', qs, rng.choice(ANGS)))
    return out


@pytest.mark.parametrize('n', [1, 2, 3, 4])
def test_decomposition_and_normal_form_reproduce_the_circuit(n):
    rng = random.Random(n)
    for _ in range(60):
        prims = rand_prims(rng, n, rng.randint(0, 25))
        env = {'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)}
        U = dense(n, prims, env)
        F, rots = PF.frame_of(n, prims)
        for label, rr in (('raw', rots), ('canon', PF._canon(F, rots))):
            if label == 'canon':
                F2 = F
            else:
                F2, _ = PF.frame_of(n, prims)
            V = U @ rot_dense(n, rr, env).conj().T          # must be the Clifford C (up to phase)
            for q in range(n):
                for G, img in (((1 << q, 0, 0), F2.X[q]), ((0, 1 << q, 0), F2.Z[q])):
                    assert np.allclose(V.conj().T @ pauli(n, G) @ V, pauli(n, img), atol=1e-9), (label, prims)


S4 = Ang.pi(Fraction(1, 2))


def rewrite(rng, n, prims):
    """an exactly equal circuit (up to a global phase) with a different H / CX skeleton"""
    out = []
    for p in prims:
        k = rng.random()
        if p[0] == 'h' and k < 0.3:
            q = p[1]
            out += [('ph', (q,), S4), ('h', q), ('ph', (q,), S4), ('h', q), ('ph', (q,), S4)]
        elif p[0] == 'cx' and k < 0.3:
            a, b = p[1], p[2]
            out += [('h', b), ('ph', (a,), S4), ('ph', (b,), S4), ('ph', (a, b), -S4), ('h', b)]
        elif p[0] == 'ph' and len(p[1]) == 1 and k < 0.3:
            A = p[2]
            out += [('ph', p[1], A - Ang.pi(Fraction(1, 4))), ('ph', p[1], Ang.pi(Fraction(1, 4)))]
        else:
            out.append(p)
        if rng.random() < 0.1:
            q = rng.randrange(n)
            out += [('h', q), ('h', q)]
        if rng.random() < 0.1 and n > 1:
            a, b = rng.sample(range(n), 2)
            out += [('cx', a, b), ('cx', a, b)]
    return out


def mutate(rng, n, prims):
    out = list(prims)
    idx = [i for i, p in enumerate(out) if p[0] in ('ph', 'h', 'cx')]
    if not idx:
        return None
    i = rng.choice(idx)
    p = out[i]
    k = rng.random()
    if p[0] == 'ph':
        if k < 0.4:
            out[i] = ('ph', p[1], p[2] + Ang.pi(Fraction(1, 8)))
        elif k < 0.7:
            out[i] = ('ph', p[1], -p[2])
        else:
            out[i] = ('ph', tuple((q + 1) % n for q in p[1]), p[2])
    else:
        del out[i]
    return out


@pytest.mark.parametrize('n', [1, 2, 3, 4])
def test_rewrites_proved_and_mutants_never(n):
    rng = random.Random(40 + n)
    proved = rejected = 0
    for _ in range(80):
        a = rand_prims(rng, n, rng.randint(1, 20))
        b = rewrite(rng, n, a)
        env = {'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)}
        assert eq_phase(dense(n, a, env), dense(n, b, env))
        r = PF.prove_frame(n, b, a)
        assert r['verdict'] == 'PROVED', r
        proved += 1
        m = mutate(rng, n, b)
        if m is None:
            continue
        envs = [{'p:a': rng.uniform(-3, 3), 'p:b': rng.uniform(-3, 3)} for _ in range(3)]
        if all(eq_phase(dense(n, a, e), dense(n, m, e)) for e in envs):
            continue                    # the mutant happens to be equal (e.g. a phase of pi on a sign flip)
        assert PF.prove_frame(n, m, a)['verdict'] != 'PROVED', m
        rejected += 1
    assert proved == 80 and rejected > 30
