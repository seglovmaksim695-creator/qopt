# SPDX-License-Identifier: Apache-2.0
"""V20: `qoptct check` on 30..100 qubits.  Truth is analytic: A*G*B against A*B differs by min_phi ||G - e^{i phi} I||
for every A, B (unitary invariance), so a deleted / inserted gate or a shifted angle has a known distance at any size."""
import math
import random

import pytest

from qoptct.check.core import check_texts

PROVED = ('PROVED', 'PROVED-WITHIN-EPS')


def qft_like(n, seed, cut=40):
    """layers of h, cu1(pi/2^k) (k < cut) and a CX ladder; OpenQASM 2 text"""
    rng = random.Random(seed)
    L = ['OPENQASM 2.0;', 'include "qelib1.inc";', 'qreg q[%d];' % n]
    for i in range(n):
        L.append('h q[%d];' % i)
        for j in range(i + 1, min(n, i + 6)):
            k = rng.randrange(1, cut)
            L.append('cu1(pi/%d) q[%d],q[%d];' % (2 ** k, j, i))
        if i + 1 < n:
            L.append('cx q[%d],q[%d];' % (i, i + 1))
        L.append('rz(%r) q[%d];' % (rng.uniform(-3, 3), i))
    return '\n'.join(L) + '\n'


def compile_o1(text):
    from qiskit import qasm2, transpile
    qc = qasm2.loads(text, include_path=qasm2.LEGACY_INCLUDE_PATH, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    return qasm2.dumps(transpile(qc, basis_gates=['rz', 'sx', 'x', 'cx'], optimization_level=1, seed_transpiler=0))


def d_rz(t):
    return 2 * math.sin(abs(t) / 4)


@pytest.mark.parametrize('n', [30, 64])
def test_large_compiled_output_proved(n):
    inp = qft_like(n, n, cut=20)
    r = check_texts(inp, compile_o1(inp), eps='1e-12', budget=60.0, refute=False)
    assert r['status'] == 'PROVED-WITHIN-EPS', (r['status'], r.get('why'))
    assert float(r['bound']['total_upper']) <= 1e-12


@pytest.mark.parametrize('n', [30, 64])
def test_large_mutants_never_falsely_proved(n):
    """one gate deleted / inserted or one angle shifted: never PROVED; PROVED-WITHIN-EPS only with bound >= d"""
    rng = random.Random(1000 + n)
    inp = qft_like(n, n, cut=20)
    lines = compile_o1(inp).splitlines()
    gl = [i for i, s in enumerate(lines) if s.startswith(('rz(', 'sx ', 'x ', 'cx '))]
    rzl = [i for i in gl if lines[i].startswith('rz(')]
    seen = 0
    for kind in ['delete-cx', 'delete-sx', 'insert-x', 'insert-cx', 'shift-1e-6', 'shift-1e-9', 'shift-1e-13']:
        L = list(lines)
        if kind.startswith('delete'):
            g = kind.split('-')[1]
            i = rng.choice([j for j in gl if lines[j].startswith(g + ' ')])
            del L[i]
            d = math.sqrt(2) if g == 'cx' else 2 * math.sin(math.pi / 8)        # sx: eigenphases 0, pi/2
        elif kind.startswith('insert'):
            i = rng.choice(gl)
            L.insert(i + 1, 'x q[3];' if kind == 'insert-x' else 'cx q[1],q[%d];' % (n - 1))
            d = math.sqrt(2)
        else:
            dl = float(kind.split('-', 1)[1])
            i = rng.choice(rzl)
            ang = float(eval(L[i][3:L[i].index(')')], {'pi': math.pi}))  # noqa: S307 -- our own text
            L[i] = 'rz(%r) %s' % (ang + dl, L[i][L[i].index(')') + 2:])
            d = d_rz((ang + dl) - ang)
        r = check_texts(inp, '\n'.join(L) + '\n', eps='1e-12', budget=30.0, refute=False)
        assert r['status'] != 'PROVED', (kind, r)
        if r['status'] == 'PROVED-WITHIN-EPS':
            assert d <= float(r['bound']['total_upper']) * (1 + 1e-6) + 1e-15, (kind, d, r['bound'])
            seen += 1
    assert seen <= 1          # only the 1e-13 shift may be within eps


def test_dropped_small_rotation_needs_its_eps():
    """IN has an extra rz(1e-9) that OUT lacks: not proved at eps 1e-12; at eps 1e-8 proved with bound >= d"""
    n = 40
    out = compile_o1(qft_like(n, 3, cut=20))
    lines = out.splitlines()
    k = next(i for i, s in enumerate(lines) if s.startswith('cx ')) + 5
    inp = '\n'.join(lines[:k] + ['rz(1e-09) q[7];'] + lines[k:]) + '\n'
    r1 = check_texts(inp, out, eps='1e-12', budget=30.0, refute=False)
    assert r1['status'] not in PROVED, r1['status']
    r2 = check_texts(inp, out, eps='1e-8', budget=30.0, refute=False)
    assert r2['status'] == 'PROVED-WITHIN-EPS', (r2['status'], r2.get('why'))
    assert float(r2['bound']['total_upper']) >= d_rz(1e-9)
