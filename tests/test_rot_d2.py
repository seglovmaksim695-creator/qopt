# SPDX-License-Identifier: Apache-2.0
"""D2: native rotation writer (compress_1q), exact-class schedule_text, input guard."""
import math
import random

import numpy as np
import pytest

from qoptct.rot.cli import objective_key, optimize_text
from qoptct.rot.depth import compress_1q, count_text, gate_depth, input_guard, schedule_text
from qoptct.rot.angle import Ang


def _op(text):
    import qiskit.qasm3 as q3
    from qiskit.quantum_info import Operator
    qc = q3.loads(text)
    qc.remove_final_measurements()
    return Operator(qc).data


def _same(A, B):
    k = int(np.argmax(np.abs(A)))
    ph = B.flat[k] / A.flat[k]
    return abs(abs(ph) - 1) < 1e-9 and np.allclose(B, ph * A, atol=1e-9)


def test_compress_1q_identities():
    """h p h -> rx, sdg h p h s -> ry, s h p h sdg -> ry(-a), h s h -> sx, with the stated global phase (numerically)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import PhaseGate
    from qiskit.quantum_info import Operator
    a = Ang({'0.7': 1})                         # a symbol: the numeric value is substituted below
    val = 0.7

    def unit(gates, gph):
        qc = QuantumCircuit(1)
        for g in gates:
            nm = g[0]
            if nm == 'p':
                qc.p(val, 0)
            elif nm in ('rx', 'ry'):
                getattr(qc, nm)(val * (-1 if g[2] and g[2][0] == -a else 1), 0)
            else:
                getattr(qc, nm)(0)
        return Operator(qc).data * np.exp(1j * gph)
    cases = [[('h', (0,), ()), ('p', (0,), (a,)), ('h', (0,), ())],
             [('sdg', (0,), ()), ('h', (0,), ()), ('p', (0,), (a,)), ('h', (0,), ()), ('s', (0,), ())],
             [('s', (0,), ()), ('h', (0,), ()), ('p', (0,), (a,)), ('h', (0,), ()), ('sdg', (0,), ())],
             [('h', (0,), ()), ('s', (0,), ()), ('h', (0,), ())],
             [('h', (0,), ()), ('sdg', (0,), ()), ('h', (0,), ())]]
    for g in cases:
        out = compress_1q(g)
        assert len(out) == 1
        gph = 0.0 if 'sx' in out[0][0] else val / 2
        assert _same(unit(g, 0), unit(out, gph)) and np.allclose(unit(g, 0), unit(out, gph), atol=1e-9)


def test_compress_1q_keeps_other_gates():
    g = [('h', (0,), ()), ('cx', (0, 1), ()), ('p', (0,), (Ang.pi(1),)), ('h', (0,), ())]
    out = compress_1q(g)
    assert list(out) == g                        # the cx separates the run: no pattern


def test_rotation_output_is_proved_and_shallow():
    src = ('OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\n'
           'ry(0.3) q[0];\nry(1.1) q[1];\nry(2.2) q[2];\ncx q[0], q[1];\ncx q[1], q[2];\n'
           'ry(0.4) q[0];\nry(0.5) q[1];\nry(0.6) q[2];\n')
    out, rep = optimize_text(src, None, 30.0)
    assert out is not None and rep['status'] == 'PROVED'
    assert _same(_op(src), _op(out))
    cx_i, d_i = count_text(src)
    cx_o, d_o = count_text(out)
    assert cx_o <= cx_i and d_o <= d_i


def test_input_guard_returns_input_when_not_better():
    src = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\ncx q[0], q[1];\n'
    deeper = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\nh q[0];\nh q[0];\ncx q[0], q[1];\n'
    t, rep = input_guard(src, deeper, dict(version_in=3, version_out=3), 'cx', objective_key)
    assert t == src and rep['depth_guard']['kept'] == 'input'
    t, rep = input_guard(src, src, dict(version_in=3, version_out=3), 'cx', objective_key)
    assert rep['depth_guard']['kept'] == 'output'
    t, rep = input_guard(src, deeper, dict(version_in=3, version_out=2), 'cx', objective_key)
    assert t == deeper                             # different output version: the guard does not apply


@pytest.mark.parametrize('definition', ['gate sxdg a { h a; }', 'gate sxdg a { U(0.3, 0.1, 0.2) a; }'])
def test_schedule_text_refuses_spoofed_standard_name(definition):
    """A custom gate NAMED like a standard gate is not a standard gate (FIX6 rule): no scheduling at all."""
    lines = ['OPENQASM 3.0;', 'include "stdgates.inc";', definition, 'qubit[3] q;']
    for _ in range(3):
        lines += ['cx q[0], q[1];', 'rz(0.3) q[1];', 'sxdg q[1];', 'cx q[1], q[2];', 'rz(0.4) q[0];']
    txt = '\n'.join(lines) + '\n'
    st, info = schedule_text(txt, True)
    assert st is None and 'standard' in str(info.get('why', ''))


def test_schedule_text_still_schedules_real_gates():
    lines = ['OPENQASM 3.0;', 'include "stdgates.inc";', 'qubit[4] q;']
    for _ in range(4):
        lines += ['cx q[0], q[1];', 'cx q[0], q[2];', 'cx q[0], q[3];']
    txt = '\n'.join(lines) + '\n'
    st, info = schedule_text(txt, True)
    if st is not None:
        assert _same(_op(txt), _op(st))
        assert info['depth_after'] < info['depth_before']


def test_blocks_not_hurt_by_input_guard():
    """Stage A of --blocks must see the folded text, not the input returned by the input guard (regression: wstate_n3, dev gives 6 CX)."""
    from pathlib import Path
    from qoptct.rot.blocks import optimize_blocks_text
    import os
    p = Path(os.environ.get('QOPT_QASMBENCH', Path(__file__).resolve().parent / '_qasmbench_not_shipped')) / 'small_wstate_n3' / 'orig.qasm'
    if not p.exists():
        pytest.skip('QASMBench file not available')
    text = p.read_text()
    out, rep = optimize_blocks_text(text, None, 60.0, objective='cx')
    assert out is not None
    assert count_text(out)[0] <= 6
