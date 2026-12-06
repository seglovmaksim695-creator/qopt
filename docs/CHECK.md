# `qoptct check`: checking the output of a foreign compiler (v0.12 prototype)

```
qoptct check IN.qasm OUT.qasm [--eps 1e-12] [--perm 2,0,1] [--budget 30] [--report r.json] [--json] [--no-refute]
```

IN is the circuit given to a compiler (Qiskit, TKET, PyZX, ...), OUT is what it returned (OpenQASM 2 or 3).
The answer is one of four statuses; exit codes in brackets.

| status | meaning | exit |
|---|---|---|
| `PROVED` | OUT = IN exactly, up to a global phase (no floating-point angle involved, both files confirmed by the standard reader) | 0 |
| `PROVED-WITHIN-EPS` | a twin of OUT is proved equal to IN and a rigorous bound of the operator-norm distance (up to a global phase) is <= `--eps` | 0 |
| `REFUTED` | a concrete input state is mapped to different states (distance > max(1e-6, eps)); the state is printed / in the report | 1 |
| `UNKNOWN` | everything else: no prover finished in the budget, the file is not readable, different qubit counts, ... | 2 |

Usage / input errors (missing file, bad `--perm`) give exit 3.  `UNKNOWN` is the honest default: it means
"not proved and no counterexample found", never "probably fine".

## Order of the stages
standard-reader gate (Qiskit must read both files exactly as qoptct does) -> aligned path sums -> Pauli-frame normal
form -> miter (path-sum reductions) -> epsilon status (exact twin + rigorous bound, no floating point in the bound)
-> numerical refutation (Qiskit Operator up to 10 qubits, state vectors up to 20 qubits).  The report (`--report`) lists every stage with its
verdict and time.

## Qubit permutation
Compilers that route or elide swaps (Qiskit `final_layout`, TKET implicit permutation) return a circuit whose qubits are
permuted.  This is never guessed.  Pass `--perm p0,p1,...`: "qubit i of IN is on wire p[i] of OUT".  The swaps that
undo it are appended to the text of OUT before anything is read and are printed in the report.  Qiskit:
`[final_layout.get_virtual_bits()[q] for q in circuit.qubits]`; TKET: the inverse of the map
`circuit.implicit_qubit_permutation()` (see work/V12/scripts/gen_cases.py and calib_perm.py in the lab folder).  A wrong
permutation gives REFUTED or UNKNOWN, never PROVED.  Circuits with measurements cannot be permuted (error).

## What it does not do
- Equality up to a global phase only (OpenQASM 2 has no global phase).
- REFUTED is established by the standard reader (Qiskit) simulation in double precision with a margin of 1e-9;
  it is about the files, not about hardware.
- Different qubit counts (ancillas), measurements/classical control in the refutation, > 20 qubits: UNKNOWN.
- The eps status needs the angles of OUT to be near angles of IN (k pi/4, +-a, +-a+-b within 64 ulp); otherwise UNKNOWN.

A CI example: `docs/github-action-check.yml` (not published).
