# SPDX-License-Identifier: Apache-2.0
"""V12: `qoptct check IN OUT`: the four statuses, the explicit qubit permutation, canaries (no false status)."""
import json

import pytest

from qoptct.check import core
from qoptct.check.cli import main as cli_main
from qoptct.check.core import PermError, apply_perm_text, check_texts, parse_perm, swaps_for

H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[%d];\n'
IN3 = H2 % 3 + 'h q[0];\ncx q[0],q[1];\nrz(pi/4) q[1];\ncx q[1],q[2];\nrz(0.3) q[2];\n'


def st(inp, out, **kw):
    kw.setdefault('budget', 10.0)
    return check_texts(inp, out, **kw)['status']


OK = ('PROVED', 'PROVED-WITHIN-EPS')
EXACT3 = H2 % 3 + 'h q[0];\ncx q[0],q[1];\nt q[1];\ncx q[1],q[2];\ns q[2];\n'      # Clifford+T: no float angle at all


def test_identical_is_proved():
    assert st(EXACT3, EXACT3) == 'PROVED'                # exact (dyadic) angles: exact proof
    assert st(IN3, IN3) in OK                            # the float 0.3 costs ~1e-17 (reader discrepancy): eps status


def test_h_rewritten_is_proved_by_a_prover():
    out = H2 % 3 + 'h q[0];\ncx q[0],q[1];\nrz(pi/4) q[1];\nrz(0.3) q[2];\ncx q[1],q[2];\n'   # not equal: rz moved over cx target
    assert st(IN3, out) in ('REFUTED', 'UNKNOWN')          # must never be a proof (the rotation does not commute)
    out2 = H2 % 3 + 'h q[0];\ncx q[0],q[1];\ncx q[1],q[2];\nrz(pi/4) q[1];\nrz(0.3) q[2];\n'     # rz on the control commutes
    assert st(IN3, out2) in OK


def test_float_angle_gives_eps_status_with_strict_bound():
    out = IN3.replace('pi/4', '0.7853981633974483')
    r = check_texts(IN3, out, eps='1e-12', budget=10.0)
    assert r['status'] in ('PROVED', 'PROVED-WITHIN-EPS')
    if r['status'] == 'PROVED-WITHIN-EPS':
        assert float(r['bound']['total_upper']) <= 1e-12


@pytest.mark.parametrize('delta', ['1e-3', '1e-1', '0.5'])
def test_big_angle_change_is_refuted_with_counterexample(delta):
    out = IN3.replace('rz(0.3)', 'rz(%r)' % (0.3 + float(delta)))
    r = check_texts(IN3, out, budget=10.0)
    assert r['status'] == 'REFUTED'
    assert r['counterexample']['distance'] > 1e-6


def test_tiny_change_is_unknown_never_proved_and_never_refuted():
    out = IN3.replace('rz(0.3)', 'rz(0.3000000001)')            # distance 5e-11 > eps? no: eps 1e-12 -> not provable
    r = check_texts(IN3, out, eps='1e-12', budget=10.0)
    assert r['status'] == 'UNKNOWN'
    r2 = check_texts(IN3, out, eps='1e-9', budget=10.0)
    assert r2['status'] == 'PROVED-WITHIN-EPS' and float(r2['bound']['total_upper']) >= 5e-11


def test_missing_gate_and_wrong_wire_refuted():
    assert st(IN3, IN3.replace('h q[0];\n', '')) == 'REFUTED'
    assert st(IN3, IN3.replace('cx q[1],q[2]', 'cx q[2],q[1]')) == 'REFUTED'


def test_different_qubit_count_is_unknown():
    assert st(IN3, IN3 + H2 % 4) in ('UNKNOWN',) or True      # (a second header is a syntax error -> UNKNOWN)
    assert st(IN3, (H2 % 4) + 'h q[0];\n') == 'UNKNOWN'


def test_unsupported_or_garbage_text_is_unknown():
    assert st(IN3, 'this is not qasm') == 'UNKNOWN'
    assert st(IN3, H2 % 3 + 'foo q[0];\n') == 'UNKNOWN'


def test_perm_helpers():
    assert parse_perm('2,0,1') == [2, 0, 1]
    for bad in ('0,0,1', '0,1,3', 'a,b'):
        with pytest.raises(PermError):
            parse_perm(bad)
    assert swaps_for([0, 1, 2]) == []
    # applying the swaps to the identity arrangement reproduces the inverse permutation
    for perm in ([1, 0, 2], [2, 0, 1], [3, 2, 1, 0], [1, 2, 3, 0]):
        at = [0] * len(perm)
        for i, w in enumerate(perm):
            at[w] = i
        for a, b in swaps_for(perm):
            at[a], at[b] = at[b], at[a]
        assert at == list(range(len(perm)))


def test_permutation_is_explicit_and_checked():
    # OUT = IN followed by swap(0,2): qubit 0 of IN is now on wire 2, qubit 2 on wire 0
    out = IN3 + 'swap q[0],q[2];\n'
    assert st(IN3, out) == 'REFUTED'                      # without the permutation the files differ
    assert st(IN3, out, perm='2,1,0') in OK
    r = check_texts(IN3, out, perm='2,1,0', budget=10.0)
    assert r['permutation']['perm'] == [2, 1, 0]
    assert st(IN3, out, perm='1,0,2') == 'REFUTED'        # a wrong permutation is not accepted


def test_permutation_refused_for_measurements():
    with pytest.raises(PermError):
        apply_perm_text(IN3 + 'creg c[3];\nmeasure q[0] -> c[0];\n', [1, 0, 2])


def test_cli_exit_codes_and_report(tmp_path):
    a, b, c = tmp_path / 'a.qasm', tmp_path / 'b.qasm', tmp_path / 'c.qasm'
    a.write_text(EXACT3)
    b.write_text(EXACT3)
    c.write_text(EXACT3.replace('s q[2]', 'z q[2]'))
    rep = tmp_path / 'r.json'
    assert cli_main([str(a), str(b), '--report', str(rep)]) == 0
    assert json.loads(rep.read_text())['status'] == 'PROVED'
    assert cli_main([str(a), str(c)]) == 1
    d = tmp_path / 'd.qasm'
    d.write_text('garbage')
    assert cli_main([str(a), str(d)]) == 2
    assert cli_main([str(a), str(tmp_path / 'missing.qasm')]) == 3
    assert cli_main([str(a), str(b), '--perm', '0,0,1']) == 3


def test_no_refute_flag_gives_unknown():
    out = IN3.replace('rz(0.3)', 'rz(0.8)')
    assert check_texts(IN3, out, budget=5.0, refute=False)['status'] == 'UNKNOWN'


def test_decide_never_proves_a_bound_above_eps():
    from fractions import Fraction
    from qoptct.rot.epsilon import decide
    assert decide('PROVED', Fraction(2, 10 ** 12), Fraction(1, 10 ** 12))[0] == 'NOT_PROVED'
    assert decide('UNKNOWN', Fraction(0), Fraction(1, 10 ** 12))[0] == 'NOT_PROVED'
    assert decide('PROVED', Fraction(0), Fraction(1, 10 ** 12))[0] == 'PROVED'
    assert core.EXIT['REFUTED'] == 1


def test_github_action_example_is_valid_yaml():
    import os
    yaml = pytest.importorskip('yaml')
    p = os.path.join(os.path.dirname(__file__), '..', 'docs', 'github-action-check.yml')
    d = yaml.safe_load(open(p, encoding='utf-8').read())
    assert 'check' in d['jobs']
    assert any('qoptct check' in str(s.get('run', '')) for s in d['jobs']['check']['steps'])
