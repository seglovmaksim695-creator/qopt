"""Example 1: optimize a Toffoli network (Feynman .qc), see how the result was checked, prove it again.

Run:  python docs/examples/example1_qc_optimize.py      (a few seconds after the first start; needs only `pip install qoptct`)
"""
import json
import pathlib
import tempfile

from _common import qoptct

TOF3 = """.v 1 2 3 4 5
.i 1 2 3 4

BEGIN

H 5
Z 1 2 5
H 5
H 4
Z 3 5 4
H 4
H 5
Z 1 2 5
H 5

END
"""

work = pathlib.Path(tempfile.mkdtemp(prefix="qoptct_ex1_"))
src, out, rep = work / "tof_3.qc", work / "tof_3_opt.qc", work / "report.json"
src.write_text(TOF3)

# --fast: cheap and reproducible search; the result is written only if it was checked against the input.
qoptct("optimize", src, "-o", out, "--fast", "--report", rep, "--require-proof")
r = json.loads(rep.read_text())
fin = r["final"]
print("how the result was checked (verification):", r["verification"], "| final.verification:", fin.get("verification"))
assert r["verification"] in ("proved-exact", "proved-zx"), "with --require-proof only a proof is accepted"

# Independent exact proof of the written file against the input (exit code 0 = PROVED).
code, text = qoptct("prove", out, src)
assert json.loads(text)["status"] == "PROVED"
print("OK: written", out)
