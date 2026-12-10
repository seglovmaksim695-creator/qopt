# SPDX-License-Identifier: Apache-2.0
"""T1: commutation-aware cancellation (qoptct.rot.opt.cancel_comm) and its use in optimize_prims."""
from qoptct.rot.cli import optimize_text
from qoptct.rot.opt import cancel_comm, cx_cost, optimize_prims


def test_cx_cancels_through_commuting_gates():
    a = ('ph', (0,), None)          # a Z-type gate on the control (angle irrelevant for the structure test)
    prims = [('cx', 0, 1), a, ('x', 1), ('cx', 0, 2), ('cx', 0, 1)]
    out = cancel_comm(prims)
    assert ('cx', 0, 1) not in out
    assert out == [a, ('x', 1), ('cx', 0, 2)]


def test_cx_does_not_cancel_through_non_commuting_gates():
    for mid in [('h', 0), ('h', 1), ('x', 0), ('ph', (1,), None), ('cx', 1, 0), ('cx', 2, 0), ('swap', 0, 2), ('ph', (0, 1), None)]:
        prims = [('cx', 0, 1), mid, ('cx', 0, 1)]
        assert cancel_comm(prims) == prims, mid


def test_x_cancels_through_cx_target():
    prims = [('x', 1), ('cx', 0, 1), ('x', 1)]
    assert cancel_comm(prims) == [('cx', 0, 1)]
    prims = [('x', 0), ('cx', 0, 1), ('x', 0)]
    assert cancel_comm(prims) == prims


SIMON = '''OPENQASM 2.0;
include "qelib1.inc";
qreg q[4];
h q[0];
h q[1];
cx q[0],q[2];
t q[0];
cx q[1],q[3];
cx q[0],q[3];
x q[2];
cx q[0],q[2];
rz(0.3) q[1];
cx q[1],q[3];
h q[0];
h q[1];
'''


def test_default_optimize_uses_it_and_is_proved():
    out, rep = optimize_text(SIMON)
    assert rep['status'] == 'PROVED'
    assert rep['after']['cx_total'] < rep['before']['cx_total']


def test_never_more_cx_than_plain_run():
    from qoptct.rot.qasm import loads
    c = loads(SIMON)
    n, prims = c.prims()
    assert cx_cost(optimize_prims(n, prims, comm=True)) <= cx_cost(optimize_prims(n, prims, comm=False))
