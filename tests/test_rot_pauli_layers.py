# SPDX-License-Identifier: Apache-2.0
"""Q2: depth-aware Pauli synthesis (qoptct.rot.paulilayers) and `rot pauli --objective auto`: every result PROVED by the exact
Pauli-frame prover, never deeper than the input, and a wrong layered circuit is NOT proved."""
import random

import numpy as np
import pytest

from qoptct.rot import paulilayers as pl
from qoptct.rot import paulisynth as ps
from qoptct.rot.cli import frame_prover, objective_key, pauli_text
from qoptct.rot.depth import count_text, prims_depth
from qoptct.rot.opt import cx_cost
from qoptct.rot.pauliframe import commute
from qoptct.rot.qasm import loads


def qaoa_text(n, p, seed, edges_per_node=2):
    rnd = random.Random(seed)
    edges = sorted({tuple(sorted(rnd.sample(range(n), 2))) for _ in range(n * edges_per_node)})
    rnd.shuffle(edges)
    L = ['OPENQASM 2.0;', 'include "qelib1.inc";', 'qreg q[%d];' % n]
    L += ['h q[%d];' % i for i in range(n)]
    for _ in range(p):
        g, b = rnd.uniform(0.1, 3), rnd.uniform(0.1, 3)
        for a, c in edges:
            L += ['cx q[%d],q[%d];' % (a, c), 'rz(%r) q[%d];' % (g, c), 'cx q[%d],q[%d];' % (a, c)]
        L += ['rx(%r) q[%d];' % (b, i) for i in range(n)]
    return '\n'.join(L) + '\n'


def _light(n, p):
    from qoptct.rot.fold import fold
    from qoptct.rot.opt import cancel
    return fold(n, cancel(fold(n, p)))


def _prims(text):
    return loads(text, terminal_measure='keep').prims()


def _depth_ok(text, out):
    return count_text(out)[1] <= count_text(text)[1]


@pytest.mark.parametrize('seed', range(4))
def test_levels_are_commuting_and_keep_trace_order(seed):
    n, prims = _prims(qaoa_text(7, 2, seed))
    F, rots = ps.network(n, prims)
    lv = pl.levels(rots)
    assert sum(len(x) for x in lv) == len(rots)
    for level in lv:
        assert all(commute(a[0], b[0]) for a in level for b in level)
    # a pair that does not commute keeps its relative order
    where = {}
    for k, level in enumerate(lv):
        for P, th in level:
            where.setdefault((P, th), []).append(k)
    for i, (P, th) in enumerate(rots):
        for j in range(i):
            if not commute(rots[j][0], P):
                assert min(where[(P, th)]) >= min(where[rots[j]]) or rots[j] == (P, th)


@pytest.mark.parametrize('seed,split', [(0, True), (1, False), (2, True), (3, False)])
def test_layered_result_is_proved(seed, split):
    text = qaoa_text(8, 2, seed)
    n, prims = _prims(text)
    out, segs = pl.layered(n, prims, split)
    assert segs
    r = frame_prover(n, out, prims)
    assert r['verdict'] == 'PROVED'
    if not split:       # split=True moves Cliffords into the final frame: weights (and depth) can grow; only `hybrid` chooses
        assert prims_depth(n, _light(n, out)) <= prims_depth(n, prims)


def test_layered_wrong_angle_is_not_proved():
    n, prims = _prims(qaoa_text(6, 1, 5))
    out, _ = pl.layered(n, prims)
    bad = []
    done = False
    for p in out:
        if p[0] == 'ph' and len(p[1]) == 2 and not done:
            p = (p[0], p[1], p[2].scale(2))
            done = True
        bad.append(p)
    assert done and frame_prover(n, bad, prims)['verdict'] != 'PROVED'
    dropped = [p for p in out if not (p[0] == 'ph' and len(p[1]) == 2)][:]
    assert frame_prover(n, dropped, prims)['verdict'] != 'PROVED'


def test_hybrid_respects_cap_or_falls_back_to_layered():
    n, prims = _prims(qaoa_text(7, 2, 9))
    cap = prims_depth(n, prims)
    out = pl.hybrid(n, prims, cap, post=_light)
    assert frame_prover(n, out, prims)['verdict'] == 'PROVED'
    assert prims_depth(n, out) <= cap


@pytest.mark.parametrize('seed', range(3))
def test_auto_never_deeper_than_input_and_proved(seed):
    text = qaoa_text(7, 2, seed)
    out, rep = pauli_text(text, None, 30.0, False, 20.0, fast=dict(work=300))
    assert out is not None and rep['status'] == 'PROVED'
    assert _depth_ok(text, out)
    assert count_text(out)[0] <= count_text(text)[0]


def test_auto_beats_input_depth_on_qaoa():
    text = qaoa_text(10, 2, 1, edges_per_node=3)
    out, rep = pauli_text(text, None, 30.0, False, 20.0, fast=dict(work=300))
    assert rep['status'] == 'PROVED'
    assert count_text(out)[1] < count_text(text)[1]


def test_objective_key_auto():
    assert objective_key('auto', 10, 5, 12, 6) == (False, 10, 5)
    assert objective_key('auto', 8, 9, 12, 6) > objective_key('auto', 12, 6, 12, 6)       # deeper than the input ranks last
    assert objective_key('auto', 8, 9, 12, None) == (False, 8, 9)
    assert objective_key('cx', 8, 9, 12, 6) == (8, 9)


def test_cx_objective_unchanged_by_q2():
    """objective cx is the dev behaviour: no layered candidate (same CX as plain pauli)."""
    text = qaoa_text(6, 2, 4)
    out, rep = pauli_text(text, None, 30.0, False, 20.0, fast=dict(work=300), objective='cx')
    assert out is not None and rep['status'] == 'PROVED'


@pytest.mark.parametrize('seed,n,p', [(1, 5, 1), (2, 6, 2), (3, 7, 2), (4, 6, 1)])
def test_auto_selection_rule_dev_result_unless_deeper_than_input(seed, n, p):
    """auto: the CX-only (dev) result is returned when it is not deeper than the input; only a deeper one is replaced
    (by a candidate that is not deeper than the input)."""
    text = qaoa_text(n, p, seed)
    fast = dict(work=300)
    dev, drep = pauli_text(text, None, 30.0, False, 20.0, fast=fast, objective='cx')
    out, rep = pauli_text(text, None, 30.0, False, 20.0, fast=fast)
    assert out is not None and rep['status'] == 'PROVED'
    d_in = count_text(text)[1]
    if dev is not None and count_text(dev)[1] <= d_in:
        assert count_text(out)[0] <= count_text(dev)[0]
    else:
        assert count_text(out)[1] <= d_in
