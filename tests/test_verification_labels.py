"""0.9: every result says HOW it was checked (proved-exact | proved-zx | checked-numeric | input-returned);
only proved-* is called a proof; --require-proof extends to the unitary modes (default, --fast, plugin)."""
import json
import pathlib
import subprocess
import sys

import pytest

import qoptct
from qoptct import fast as qfast
from qoptct import qopt_core as qc

ROOT = pathlib.Path(__file__).resolve().parents[1]
BENCH = ROOT / "bench_qc"


def cli(*args, timeout=300):
    code = 'import sys; from qoptct.qopt_core import main; sys.argv[0] = "qoptct"; main()'
    r = subprocess.run([sys.executable, '-c', code, *args], capture_output=True, text=True, cwd=str(ROOT), timeout=timeout)
    return r


def report(r):
    assert r.returncode == 0, r.stderr[-800:]
    return json.loads(r.stdout.strip().splitlines()[-1])


def twelve():
    names = [f"q{i}" for i in range(12)]
    ref = [("cx", (0, 1)), ("t", (2,)), ("cx", (3, 4)), ("h", (5,))]
    return names, ref


def no_exact(monkeypatch):
    monkeypatch.setattr(qfast, "_exact_status", lambda *a, **k: None)


def no_zx(monkeypatch):
    sys.path.insert(0, str(ROOT / "proto2"))
    import bench_real

    def boom(*a, **k):
        raise RuntimeError("no PyZX in this test")
    monkeypatch.setattr(bench_real, "ours_to_zx", boom)


# ---- the four labels -----------------------------------------------------------------------------------------
def test_label_proved_exact_cli_fast(tmp_path):
    rep = report(cli("optimize", str(BENCH / "tof_3.qc"), "--fast", "--no-cache", "-o", str(tmp_path / "o.qc")))
    assert rep["verification"] == rep["final"]["verification"] == "proved-exact"
    assert rep["up_to_global_phase"] is True and rep["final"]["up_to_global_phase"] is True


def test_label_proved_exact_cli_default(tmp_path):
    rep = report(cli("optimize", str(BENCH / "tof_3.qc"), "-o", str(tmp_path / "o.qc"), "--time-limit", "120"))
    assert rep["final"]["verification"] == "proved-exact"
    assert rep["verified"] is True


def test_label_proved_zx(monkeypatch):
    names, ref = twelve()
    no_exact(monkeypatch)
    ok, label = qc.prove_how(list(ref), ref, 12, names)
    assert (ok, label) == (True, "proved-zx")


def test_label_checked_numeric_is_not_a_proof(monkeypatch):
    names, ref = twelve()
    no_exact(monkeypatch); no_zx(monkeypatch)
    ok, label = qc.prove_how(list(ref), ref, 12, names)
    assert (ok, label) == (True, "checked-numeric")
    assert not qc.is_proof(label)
    assert qc.is_proof("proved-exact") and qc.is_proof("proved-zx") and not qc.is_proof("input-returned")


def test_label_small_circuit_operator_only_is_numeric(monkeypatch):
    names = ["a", "b", "c"]
    ref = [("cx", (0, 1)), ("t", (2,))]
    no_exact(monkeypatch)
    assert qc.prove_how(list(ref), ref, 3, names) == (True, "checked-numeric")


def test_label_input_returned(tmp_path):
    p = tmp_path / "one.qc"
    p.write_text(".v a b\n\nBEGIN\ntof a b\nEND\n")
    rep = report(cli("optimize", str(p), "--fast", "--no-cache", "-o", str(tmp_path / "o.qc")))
    assert rep["verification"] == rep["final"]["verification"] == "input-returned"
    assert rep["up_to_global_phase"] is False
    info = {}
    qoptct.optimize(str(p), fast=True, info=info, use_cache=False)
    assert info["verification"] == "input-returned"


def test_refuted_candidate_gets_no_label():
    names, ref = twelve()
    wrong = [("cx", (0, 1)), ("tdg", (2,)), ("cx", (3, 4)), ("h", (5,))]
    ok, label = qc.prove_how(wrong, ref, 12, names)
    assert ok is False and label == "refuted"


# ---- --require-proof in the unitary modes --------------------------------------------------------------------
def test_require_proof_fast_returns_input_without_proof(monkeypatch, tmp_path):
    no_exact(monkeypatch); no_zx(monkeypatch)
    path = str(BENCH / "tof_10.qc")  # 19 qubits: PyZX/numeric are the fallbacks
    info = {}
    names, ref, best, how = qoptct.optimize(path, fast=True, info=info, use_cache=False, require_proof=True)
    assert how is None and best == ref and info["verification"] == "input-returned" and info.get("rejected")
    info = {}
    names, ref, best, how = qoptct.optimize(path, fast=True, info=info, use_cache=False)
    assert how and info["verification"] == "checked-numeric" and best != ref


def test_require_proof_default_mode_returns_input_without_proof(monkeypatch):
    no_exact(monkeypatch); no_zx(monkeypatch)
    path = str(BENCH / "tof_3.qc")
    qc.PROG_SEC  # default mode, small circuit (Operator is a numerical check)
    info = {}
    names, ref, best, how = qoptct.optimize(path, info=info, require_proof=True)
    assert how is None and best == ref and info["verification"] == "input-returned"
    info = {}
    names, ref, best, how = qoptct.optimize(path, info=info)
    assert how and info["verification"] == "checked-numeric"


def test_require_proof_flag_does_not_leak():
    assert qc.REQUIRE_PROOF is False
    qoptct.optimize(str(BENCH / "tof_3.qc"), fast=True, use_cache=False, require_proof=True)
    assert qc.REQUIRE_PROOF is False


def test_cli_require_proof_with_proof_still_works(tmp_path):
    rep = report(cli("optimize", str(BENCH / "tof_3.qc"), "--fast", "--no-cache", "--require-proof", "-o", str(tmp_path / "o.qc")))
    assert rep["verification"] == "proved-exact" and rep["cx_out"] < rep["cx_in"]


def test_cli_require_proof_unitary_default_in_process(monkeypatch, tmp_path, capsys):
    no_exact(monkeypatch); no_zx(monkeypatch)
    monkeypatch.setattr(qc, "REQUIRE_PROOF", False)
    monkeypatch.setattr(sys, "argv", ["qoptct", "optimize", str(BENCH / "tof_3.qc"), "--require-proof", "--no-cxpass",
                                      "-o", str(tmp_path / "o.qc"), "--time-limit", "120"])
    qc._main()
    rep = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert rep["verification"] == "input-returned" and rep["cx_out"] == rep["cx_in"]
    assert rep["final"]["verification"] == "input-returned"
