# `qoptct optimize` on the example circuits (scripts/easy_examples.py)

CX and depth: both circuits rewritten to {cx, u} (a swap = 3 CX). Times are from a busy machine.

| circuit | qubits | CX before | CX after | depth before | depth after | status | proved bound | `qoptct check` | time, s |
|---|---|---|---|---|---|---|---|---|---|
| qft_8 | 8 | 68 | 63 | 58 | 37 | PROVED | 9.86e-15 | proved | 137.7 |
| qaoa_10 | 10 | 104 | 79 | 72 | 45 | PROVED-WITHIN-EPS | 6.69e-15 | UNKNOWN (not decided) | 68.1 |
| vqe_real_amp_10 | 10 | 27 | 27 | 17 | 17 | UNCHANGED | - | - (input returned) | 66.9 |
| ghz_8 | 8 | 7 | 7 | 8 | 8 | UNCHANGED | - | - (input returned) | 0.1 |

| circuit | target | 2q gates: qoptct | 2q gates: Qiskit level 3 | 2q depth: qoptct | 2q depth: Qiskit level 3 | status (label) | time, s |
|---|---|---|---|---|---|---|---|
| qaoa_10 | ibm_torino | 162 | 227 | 75 | 123 | CHECKED (checked-qcec) | 50.3 |
| qft_8 | ibm_torino | 75 | 93 | 45 | 61 | PROVED-WITHIN-EPS (proved-within-eps) | 39.7 |
