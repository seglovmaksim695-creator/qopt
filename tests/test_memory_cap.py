"""0.9: the memory cap of a module child counts the whole process tree (the exact prover works in grandchildren)."""
import subprocess
import sys
import time

from qoptct import qopt_core as qc

PARENT = r"""
import subprocess, sys, time
child = "x = bytearray(300 * 1024 * 1024); import time; time.sleep(30)"
subprocess.Popen([sys.executable, "-c", child])
time.sleep(30)
"""


def test_tree_rss_counts_grandchildren():
    p = subprocess.Popen([sys.executable, "-c", PARENT])
    try:
        seen = 0
        for _ in range(40):
            time.sleep(0.25)
            seen = qc._tree_rss_kb(p.pid)
            if seen > 250 * 1024:
                break
        direct = int(subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)], capture_output=True, text=True).stdout.strip() or 0)
        assert seen > 250 * 1024 > direct * 2, (seen, direct)
    finally:
        qc._kill_tree(p.pid)
        p.kill()


def test_cxpass_and_exact_prover_have_a_cap():
    assert 500 <= qc.CXPASS_MAX_MB <= 2500
    from qoptct import fast
    assert 500 <= fast.MAX_PROVER_MB <= 2500
