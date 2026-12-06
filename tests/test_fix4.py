"""FIX4 (AUD4): a plain str given to verify.prove is ALWAYS a path; matrix comparison by operator norm."""
import os

import numpy as np
import pytest

from qoptct import verify
from qoptct.qsource import QasmText
from qoptct.verify._parse import QasmFile

HDR = 'OPENQASM 3;\ninclude "stdgates.inc";\n'
WRONG = HDR + 'qubit[2] q;\n'                      # identity, not equal to the reference (cx)
GOOD = HDR + 'qubit[2] q;\ncx q[0], q[1];\n'


@pytest.fixture
def ref(tmp_path, monkeypatch):
    p = tmp_path / 'ref.qc'
    p.write_text('.v a b\n.i a b\nBEGIN\ntof a b\nEND\n')
    monkeypatch.chdir(tmp_path)
    return str(p)


def test_plain_str_is_path_not_text(ref):
    # AUD4 finding 1 (a2_hijack): a file named like the wrong text, holding the good circuit
    with open(WRONG, 'w') as f:
        f.write(GOOD)
    r = verify.prove(WRONG, ref, budget_sec=60)       # looks like text: refused, even though a file of that name exists
    assert r['status'] == 'UNKNOWN' and 'QasmText' in r['detail']
    os.unlink(WRONG)
    r = verify.prove(WRONG, ref, budget_sec=60)                               # no file: never read as text
    assert r['status'] == 'UNKNOWN'
    assert verify.prove_text(WRONG, ref, budget_sec=60)['status'] == 'REFUTED'
    assert verify.prove(QasmText(WRONG), ref, budget_sec=60)['status'] == 'REFUTED'


def test_hijack_file_cannot_change_the_text_answer(ref):
    with open(WRONG, 'w') as f:
        f.write(GOOD)
    assert verify.prove_text(WRONG, ref, budget_sec=60)['status'] == 'REFUTED'
    assert verify.prove(QasmText(WRONG), ref, budget_sec=60)['status'] == 'REFUTED'


def test_qasmfile_str_is_path(tmp_path):
    with pytest.raises(ValueError):
        with QasmFile(GOOD):
            pass
    with QasmFile(QasmText(GOOD)) as p:
        assert open(p).read() == GOOD


def test_check_dense_str_is_path(ref):
    from qoptct.verify import check_dense
    r = check_dense(QasmText(GOOD), ref)
    assert r['ok']
    with pytest.raises(ValueError):
        check_dense(GOOD, ref)


def test_call_contrib_passes_text_explicitly(ref):
    # the optimizer's child process gets QasmText through the JSON marker, and no hijack file can replace it
    from qoptct import qopt_core as qc
    with open(WRONG, 'w') as f:
        f.write(GOOD)
    r, why = qc.call_contrib('verify', 'prove', (QasmText(WRONG), ref, False, 60.0), seconds=60.0)
    assert why is None and r['status'] == 'REFUTED', (r, why)
    r, why = qc.call_contrib('verify', 'prove', (QasmText(GOOD), ref, False, 60.0), seconds=60.0)
    assert why is None and r['status'] == 'PROVED', (r, why)


def test_norm_close_not_per_entry():
    from qoptct.stdgate import _norm_close
    n = 1024
    U = np.eye(n, dtype=complex)
    # every entry of the difference is 5e-10 (< 1e-9), but the operator norm is n * 5e-10 = 5e-7
    D = np.full((n, n), 5e-10, dtype=complex)
    assert np.max(np.abs(D)) < 1e-9
    assert _norm_close(U, U + D) == (False, False)
    assert _norm_close(U, U) == (True, True)
    assert _norm_close(U, U + 1e-11 * np.eye(n)) == (True, True)


def test_norm_close_phase():
    from qoptct.stdgate import _norm_close
    U = np.diag([1, 1j, -1, 1]).astype(complex)
    assert _norm_close(U, np.exp(0.7j) * U) == (True, False)
    assert _norm_close(U, np.diag([1, 1j, -1, -1]).astype(complex)) == (False, False)
    assert _norm_close(U, np.zeros((4, 4))) == (False, False)
    assert _norm_close(U, np.eye(2)) == (False, False)
