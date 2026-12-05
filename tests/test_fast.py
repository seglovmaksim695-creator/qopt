"""--fast mode (qoptct.fast): same guarantee as the unitary mode (proven equal to the input or the input is returned),
exact prover first, a refuted candidate is never used, the cache is re-proven, wrong options are usage errors."""
import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

import qoptct
from qoptct import fast as qfast
from qoptct import qopt_core as qc

ROOT = pathlib.Path(__file__).resolve().parents[1]
BENCH = ROOT / "bench_qc"


def run(*args):
    code = 'import sys; from qoptct.qopt_core import main; sys.argv[0] = "qoptct"; main()'
    return subprocess.run([sys.executable, '-c', code, *args], capture_output=True, text=True, cwd=str(ROOT), timeout=300)


def operator_equal(c, ref, n):
    from qiskit.quantum_info import Operator
    import block_synth as bs
    return bool(Operator(bs.to_qc(c, n)).equiv(Operator(bs.to_qc(ref, n))))


@pytest.mark.parametrize("name", ["tof_3", "mod5_4", "barenco_tof_3"])
def test_fast_result_is_equal_and_not_worse(name, tmp_path, monkeypatch):
    monkeypatch.setenv("QOPT_CACHE", str(tmp_path))
    info = {}
    names, ref, best, how = qoptct.optimize(str(BENCH / f"{name}.qc"), fast=True, fast_sec=8, info=info, use_cache=False)
    assert how and how.startswith("fast:")
    import evo_lib
    assert evo_lib.key(best) < evo_lib.key(ref)
    assert operator_equal(best, ref, len(names))
    assert info["seconds"] < 12


def test_fast_returns_input_when_nothing_to_gain(tmp_path):
    p = tmp_path / "one.qc"
    p.write_text(".v a b\n\nBEGIN\ntof a b\nEND\n")
    names, ref, best, how = qoptct.optimize(str(p), fast=True, fast_sec=4, use_cache=False)
    assert how is None and best == ref


def test_prove_fast_rejects_wrong_circuit():
    names = ["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l"]  # 12 qubits: exact prover path
    ref = [("cx", (0, 1)), ("t", (2,)), ("cx", (3, 4))]
    wrong = [("cx", (0, 1)), ("tdg", (2,)), ("cx", (3, 4))]
    ok, how = qfast.prove_fast(qc, wrong, ref, names, __import__("time").time() + 20)
    assert ok is not True
    ok, how = qfast.prove_fast(qc, list(ref), ref, names, __import__("time").time() + 20)
    assert ok is True


def test_cache_is_reproved_and_tampering_is_ignored(tmp_path, monkeypatch):
    monkeypatch.setenv("QOPT_CACHE", str(tmp_path))
    path = str(BENCH / "tof_4.qc")
    i1 = {}
    names, ref, best, how = qoptct.optimize(path, fast=True, fast_sec=6, info=i1)
    assert how and "cache" not in i1
    i2 = {}
    _, _, best2, how2 = qoptct.optimize(path, fast=True, fast_sec=6, info=i2)
    assert how2.endswith("+cache") and i2["cache"].startswith("hit, proven again") and best2 == best
    # tamper: a cached circuit that is not equal to the input must not be returned
    f = next((tmp_path / "fast").glob("*.json"))
    d = json.loads(f.read_text())
    d["circuit"] = d["circuit"][:-1]  # drop the last gate: no longer equal (and not proven)
    f.write_text(json.dumps(d))
    i3 = {}
    _, ref3, best3, how3 = qoptct.optimize(path, fast=True, fast_sec=6, info=i3)
    assert not i3.get("cache", "").startswith("hit, proven")
    assert operator_equal(best3, ref3, len(names))


def test_cli_fast_writes_proven_result_and_report(tmp_path):
    out, rep = tmp_path / "o.qc", tmp_path / "r.json"
    r = run("optimize", str(BENCH / "tof_3.qc"), "--fast", "--no-cache", "-o", str(out), "--report", str(rep))
    assert r.returncode == 0, r.stderr
    d = json.loads(rep.read_text())
    assert d["final"]["cx"] < d["cx_in"] and d["final"]["verified"] and d["fast"]["mode"] == "fast"
    p = run("prove", str(out), str(BENCH / "tof_3.qc"))
    assert p.returncode == 0, p.stdout


@pytest.mark.parametrize("extra", [["--mode", "balanced"], ["--mode", "t"], ["--meas"], ["--post"]])
def test_cli_fast_is_for_the_unitary_mode_only(extra):
    r = run("optimize", str(BENCH / "tof_3.qc"), "--fast", *extra)
    assert r.returncode == 3 and "--fast" in r.stderr
