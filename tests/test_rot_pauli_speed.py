# SPDX-License-Identifier: Apache-2.0
"""P1: speed-ups of `qoptct rot pauli` must not change results: same normal form, same outputs, work budget reproducible,
fast mode still PROVED only, canaries (wrong output) not proved."""
import pytest

from qoptct.rot import paulisynth as ps
from qoptct.rot.cli import frame_prover, pauli_text
from qoptct.rot.opt import cx_cost
from qoptct.rot.pauliframe import _canon as slow_canon, frame_of
from qoptct.rot.qasm import loads
from test_rot_pauli import TWO_LOCAL, rand_qasm


def _prims(text):
    c = loads(text, terminal_measure='keep')
    return c.prims()


@pytest.mark.parametrize('seed', range(12))
def test_fast_canon_equals_pauliframe_canon(seed):
    n, prims = _prims(rand_qasm(5, 60, seed, sym=bool(seed % 2)))
    F1, r1 = frame_of(n, prims)
    F2, r2 = frame_of(n, prims)
    a, _ = slow_canon(F1, r1)
    b, _ = ps._canon(F2, r2)
    assert a == b and F1.key() == F2.key()


def test_network_cache_returns_fresh_frames():
    n, prims = _prims(rand_qasm(4, 40, 3))
    ps.clear_cache()
    F1, r1 = ps.network(n, prims)
    F1.X[0] = (7, 7, 0)
    r1.append('junk')
    F2, r2 = ps.network(n, prims)
    F3, r3 = ps._network(n, prims)
    assert F2.key() == F3.key() and r2 == r3


def test_fast_mode_proved_and_reproducible():
    text = rand_qasm(5, 70, 11)
    o1, r1 = pauli_text(text, fast=dict(work=400))
    o2, r2 = pauli_text(text, fast=dict(work=400))
    assert o1 == o2 and r1['after'] == r2['after']
    if o1 is not None:
        assert r1['status'] == 'PROVED' and r1['proof']['method'] == 'pauli-frame'
    n, p0 = _prims(text)
    if o1 is not None:
        n2, p1 = _prims(o1)
        assert frame_prover(n, p1, p0)['verdict'] == 'PROVED'
        assert cx_cost(p1) <= cx_cost(p0)


def test_work_budget_counts_work_not_time():
    n, prims = _prims(TWO_LOCAL)
    ps.clear_cache()
    ps.set_work_limit(1)
    a = ps.pauli_optimize(n, prims, ks=(None, 8, 4))
    ps.clear_cache()
    ps.set_work_limit(1)
    b = ps.pauli_optimize(n, prims, ks=(None, 8, 4))
    ps.set_work_limit(None)
    assert a == b


def test_fast_canary_wrong_output_not_proved():
    text = TWO_LOCAL
    out, rep = pauli_text(text, fast=True)
    assert out is not None and rep['status'] == 'PROVED'
    n, p0 = _prims(text)
    n, p1 = _prims(out)
    assert frame_prover(n, p1, p0)['verdict'] == 'PROVED'
    bad = [g for i, g in enumerate(p1) if i != next(i for i, g in enumerate(p1) if g[0] == 'cx')]
    assert frame_prover(n, bad, p0)['verdict'] != 'PROVED'
