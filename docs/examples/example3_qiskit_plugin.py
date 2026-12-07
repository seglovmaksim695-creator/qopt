"""Example 3: the Qiskit transpiler plugin and the rotation pass.

Run:  python docs/examples/example3_qiskit_plugin.py      (needs only `pip install qoptct`)

A part of the circuit is replaced only when the new version is PROVED equal (require_proof=True is the default) and strictly cheaper.
`last` tells what happened and how it was checked.
"""
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator
from qiskit.transpiler import PassManager

from qoptct.qiskit_qopt import QoptPass, QoptRotPass

# --- 1. Toffoli circuit (tof_3) through transpile(): plugin names "qoptct" for the init and the optimization stage
qc = QuantumCircuit(5)
qc.ccx(0, 1, 4); qc.ccx(2, 4, 3); qc.ccx(0, 1, 4)
basis = ["h", "x", "z", "s", "sdg", "t", "tdg", "cx"]                 # Clifford+T
plain = transpile(qc, basis_gates=basis, optimization_level=3)
ours = transpile(qc, basis_gates=basis, optimization_level=3, init_method="qoptct", optimization_method="qoptct")
print("Qiskit level 3 :", dict(plain.count_ops()))
print("with qoptct    :", dict(ours.count_ops()))
assert Operator(ours).equiv(Operator(qc))             # independent check by Qiskit: same operator up to a global phase

# --- 2. The pass directly: what did it do, and how was it checked?
p = QoptPass()
PassManager([p]).run(transpile(qc, basis_gates=basis, optimization_level=0))
print("QoptPass.last:", {k: p.last[k] for k in ("runs", "replaced", "verification") if k in p.last})

# --- 3. Rotations: QoptRotPass keeps parameters and gives a rigorous label (proved-exact / proved-within-eps)
rot = QuantumCircuit(2)
rot.h(0); rot.rz(0.4, 0); rot.cx(0, 1); rot.rz(0.4, 0); rot.cx(0, 1); rot.cx(0, 1); rot.cx(0, 1); rot.rz(-0.8, 0)
rp = QoptRotPass()
out = PassManager([rp]).run(rot)
print("QoptRotPass.last:", {k: rp.last[k] for k in ("replaced", "verification", "epsilon", "cx_before", "cx_after") if k in rp.last})
assert Operator(out).equiv(Operator(rot))
print("OK")
