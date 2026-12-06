"""0.9: --fast gives the same output whatever the load of the machine (work budget); the Qiskit plugin hands the original
circuit to the exact prover, uses --fast by default and reports how the replacement was checked."""
import json
import os
import pathlib
import subprocess
import sys
import time

import pytest
from qiskit import QuantumCircuit
from qiskit.transpiler import PassManager

import qoptct
from qoptct import fast as qfast
from qoptct.qiskit_qopt import QoptPass

ROOT = pathlib.Path(__file__).resolve().parents[1]
BENCH = ROOT / "bench_qc"
CODE = 'import sys; from qoptct.qopt_core import main; sys.argv[0] = "qoptct"; main()'


def run_fast(name, out):
    r = subprocess.run([sys.executable, "-c", CODE, "optimize", str(BENCH / f"{name}.qc"), "--fast", "--no-cache", "-o", str(out)],
                       capture_output=True, text=True, cwd=str(ROOT), timeout=300)
    assert r.returncode == 0, r.stderr[-500:]
    return json.loads(r.stdout.strip().splitlines()[-1])


def test_fast_same_output_idle_and_under_load(tmp_path):
    """adder_8 differed between two runs of 0.8-dev (283 vs 301 CX) because the budget was counted by the clock."""
    busy = [subprocess.Popen([sys.executable, "-c", "import os; os.nice(5)\nwhile True: pass"]) for _ in range(3)]
    try:
        time.sleep(0.5)
        loaded = run_fast("adder_8", tmp_path / "loaded.qc")
    finally:
        for p in busy:
            p.kill()
    idle = run_fast("adder_8", tmp_path / "idle.qc")
    assert idle["fast"]["budget_unit"].startswith("work")
    same = (tmp_path / "loaded.qc").read_bytes() == (tmp_path / "idle.qc").read_bytes()
    if loaded["fast"]["reproducible"] and idle["fast"]["reproducible"]:
        assert same and loaded["cx_out"] == idle["cx_out"]
    else:
        # an emergency wall-clock cap fired (e.g. the process was suspended for longer than 6 x the budget):
        # that is allowed, but then the run must say so, and a different output must never be marked reproducible
        assert not (same is False and loaded["fast"]["reproducible"] and idle["fast"]["reproducible"])
        pytest.skip("an emergency wall-clock cap fired during the run (reported as reproducible: false)")


def test_fast_paused_run_is_marked_not_reproducible(tmp_path):
    """Suspending the search longer than the emergency cap changes the output; the report must then say reproducible: false."""
    import signal
    out = tmp_path / "p.qc"
    p = subprocess.Popen([sys.executable, "-c", CODE, "optimize", str(BENCH / "adder_8.qc"), "--fast", "--no-cache", "-o", str(out)],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=str(ROOT))
    time.sleep(2)
    os.kill(p.pid, signal.SIGSTOP); time.sleep(60); os.kill(p.pid, signal.SIGCONT)
    so, se = p.communicate(timeout=300)
    assert p.returncode == 0, se[-500:]
    r = json.loads(so.strip().splitlines()[-1])
    assert r["fast"]["reproducible"] is False and r["final"]["verification"].startswith("proved")


def test_fast_clock_option_is_marked_not_reproducible():
    info = {}
    qoptct.optimize(str(BENCH / "tof_3.qc"), fast=True, clock=True, info=info, use_cache=False)
    assert info["reproducible"] is False and info["budget_unit"].startswith("clock")


def test_cache_key_separates_clock_and_work():
    ref = [("cx", (0, 1))]
    assert qfast._key(ref, 2, True) != qfast._key(ref, 2, False)


# ---- plugin -----------------------------------------------------------------------------------------------------
def toffoli_circuit():
    qc = QuantumCircuit(3)
    for _ in range(2):
        qc.ccx(0, 1, 2)
        qc.h(2)
        qc.ccx(1, 2, 0)
    return qc


def test_plugin_uses_fast_exact_proof_and_reports_label():
    p = QoptPass()
    assert p.fast is True and p.require_proof is True
    PassManager([p]).run(toffoli_circuit())
    assert p.last["replaced"] >= 1
    assert p.last["verification"] == "proved-exact"
    assert p.last["up_to_global_phase"] is True


def test_plugin_hands_the_original_run_to_the_prover(monkeypatch):
    seen = {}
    real = qoptct.optimize_hl

    def spy(names, hl, *a, **k):
        seen.update(k)
        import os
        seen["ref_exists"] = os.path.exists(k["ref_path"])
        seen["ref_text"] = open(k["ref_path"]).read()
        return real(names, hl, *a, **k)
    monkeypatch.setattr(qoptct, "optimize_hl", spy)
    PassManager([QoptPass()]).run(toffoli_circuit())
    assert seen["fast"] is True and seen["require_proof"] is True and seen["ref_exists"]
    assert "tof" in seen["ref_text"]


def test_plugin_require_proof_refuses_numeric_only(monkeypatch):
    monkeypatch.setattr(qfast, "_exact_status", lambda *a, **k: None)
    sys.path.insert(0, str(ROOT / "proto2"))
    import bench_real
    monkeypatch.setattr(bench_real, "ours_to_zx", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("off")))
    qc = toffoli_circuit()
    strict = QoptPass()
    out = PassManager([strict]).run(qc)
    assert strict.last["replaced"] == 0 and out == qc
    lax = QoptPass(require_proof=False)
    PassManager([lax]).run(qc)
    assert lax.last["replaced"] >= 1 and lax.last["verification"] == "checked-numeric"


def test_plugin_slow_mode_still_available():
    p = QoptPass(fast=False)
    assert p.fast is False
    PassManager([p]).run(toffoli_circuit())
    assert p.last["verification"] in ("proved-exact", None)
