"""Example 2: circuits with rotation angles (OpenQASM): `rot optimize`, `rot pauli`, and `check` of another compiler's output.

Run:  python docs/examples/example2_rotations.py      (needs only `pip install qoptct`; `rot pauli` takes up to a minute)

Every output of `rot optimize` / `rot pauli` is PROVED against its input, or the input is written back and the exit code is 2.
Status words: PROVED (exactly equal), PROVED-WITHIN-EPS (equal up to a rigorous bound), see the README table of labels.
"""
import json
import pathlib
import tempfile

from qiskit import QuantumCircuit, qasm3, transpile

from _common import qoptct

work = pathlib.Path(tempfile.mkdtemp(prefix="qoptct_ex2_"))

# --- 1. rot optimize: two rotations on the same wire merge, a rotation and its inverse cancel, pi/8 + pi/8 = pi/4 = T
qc = QuantumCircuit(3)
qc.h(0); qc.rz(0.125 * 3.141592653589793, 0); qc.cx(0, 1); qc.rz(0.125 * 3.141592653589793, 0)
qc.rz(0.3, 2); qc.cx(1, 2); qc.rz(-0.3, 2); qc.cx(0, 1)
src = work / "in.qasm"
qasm3.dump(qc, src.open("w"))
out, rep = work / "opt.qasm", work / "opt.json"
qoptct("rot", "optimize", src, "-o", out, "--report", rep)
r = json.loads(rep.read_text())
print("report keys:", sorted(r)[:12], "...")
print("status:", r["status"], "| label:", r["verification"])

# --- 2. rot pauli: a VQE ansatz (TwoLocal, full entanglement, 4 qubits, angles bound); the circuit is written exactly as a
#        Clifford times Pauli rotations and re-synthesised; the output is proved by the exact Pauli-frame normal form.
#        If the new circuit has no fewer CX than `rot optimize`, the `rot optimize` result is written (report: "stage").
from qiskit.circuit.library import n_local
ansatz = n_local(4, "ry", "cx", "full", reps=1)
vqe = ansatz.assign_parameters([0.1 * (i + 1) for i in range(ansatz.num_parameters)])
vsrc, vout, vrep = work / "vqe.qasm", work / "vqe_pauli.qasm", work / "vqe_pauli.json"
qasm3.dump(vqe, vsrc.open("w"))
qoptct("rot", "pauli", vsrc, "-o", vout, "--report", vrep, "--pauli-budget", 20)
vr = json.loads(vrep.read_text())
print("stage used:", vr.get("stage"), "| status:", vr["status"], "| label:", vr.get("verification"))

# --- 3. check: is the output of ANOTHER compiler (here Qiskit, level 3) equal to its input?
other = transpile(vqe, basis_gates=["rz", "sx", "x", "cx"], optimization_level=3)
osrc = work / "vqe_qiskit.qasm"
qasm3.dump(other, osrc.open("w"))
# exit code 0 = PROVED / PROVED-WITHIN-EPS, 1 = REFUTED (counterexample), 2 = UNKNOWN; the answer is never guessed
code, _ = qoptct("check", vsrc, osrc, "--eps", "1e-10", check_codes=(0, 2))
print("check exit code:", code, "(0 = proved, 2 = unknown)")
