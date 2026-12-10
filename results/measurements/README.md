# Raw tables behind the README section "Measured results"

These are copies of the result tables of the measurement runs of the 0.10 development (December 2026). The numbers in the README come from
here; `python scripts/check_measurements.py` recomputes them from these files. Everything was measured on one Mac (10 cores, 16 GB) that was
busy with other work, so **times are only indicative**; counts (CX, T, rotations, depth) do not depend on the load.

| folder | what | files | checked by |
|---|---|---|---|
| `B1/` | 0.8 against Qiskit, TKET, PyZX, BQSKit, 1081 runs | `results.csv` | a sample of 15 rows recounted from the output files; 7 outputs compared with the input by QCEC |
| `F2/` | `--fast` against the default mode on the 23 Amy circuits | `amy_table.md` | 9 circuits re-run and compared with the input (QCEC and `Operator`); 3 re-run byte for byte |
| `R4/` | `rot optimize` and the Qiskit rotation pass, 141 circuits (MQT Bench, QASMBench) | `results.csv`, `summary.md`, `winloss.md` | 51 circuits up to 10 qubits compared with the input by `Operator`; 51 damaged copies, none proved |
| `R6/` | `rot optimize --blocks` | `results.csv`, `summary.md`, `winloss.md`, `labels.md`, `qb_table.md` | 64 circuits up to 10 qubits: all with a label, distance within the stated bound; 50 damaged copies, none proved |
| `R7/` | `rot pauli` on VQE, QAOA and QNN circuits | `results.csv`, `summary.md`, `tcount.md`, `potential.md` | 10 pairs up to 12 qubits: distance <= 1e-9; 12 damaged copies, none proved |
| `V12/` | `qoptct check` on 327 outputs of Qiskit O1/O2/O3, TKET, PyZX | `tables.md` | 40 proved pairs of 11-20 qubits compared on 3 random states (distance <= 1e-6); 60 damaged copies, none proved |
| `T1/` | `rot optimize --best` against the plain optimizer, Qiskit O3 and TKET, 141 circuits (89 with every output checked) | `summary.md` (in Russian: "вход" = input, "глубина" = depth), `results.csv` | coordinator: 75 inputs up to 12 qubits, 0 outputs unequal by `Operator` (registry T1) |
| `Q2/` | `rot pauli` in its `auto` mode on 22 VQE / QAOA / QNN circuits; cells are CX/depth | `table.md` | coordinator: 15 circuits up to 12 qubits, 0 unequal by `Operator` (registry Q2) |
| `HW3/` | hardware mode on the chip models kolkata / torino / sherbrooke (38 circuits each) and fez / brisbane / mumbai (21) | `tables.md` | coordinator: 735 rows up to 9 logical qubits, two-qubit counts recomputed, 717 labelled rows equal to the logical circuit (registry HW3) |
| `U2/` | the one-command entry `qoptct optimize` on the four shipped example circuits (README table "Before and after") | `examples.md`, `examples.json`; made by `scripts/easy_examples.py` | every changed output compared with the input by `Operator`; chip rows by the numeric layout check |
| `HW1/` | hardware mode against Qiskit O3 and TKET on three fake IBM chips (scouting run, not the final hardware code) | `tables.md` | the number of two-qubit gates recounted for 90 outputs; QCEC on 90 compressed circuits: 52 equivalent, 0 not equivalent, 38 no answer |

How to read the tables:

* An output of another tool counts only if it was compared with the input by an independent check (`check` = `equal`: `Operator` up to
  10 qubits, state vectors up to 20, QCEC above; QCEC is a check, not a proof). Outputs that failed or could not be checked are listed
  but are not in any sum. In R4/R6 this removes 6 Qiskit O3 and 18 TKET outputs that differ from the input (for Qiskit O3 by about 1e-6;
  TKET by more), and the sums are taken over the circuits that all tools in the table got checked.
* Outputs of qoptct count if they carry a proof label (`verification` column) or were compared by the same independent check.
* A win is "fewer CX than the best other tool on that circuit"; ties are not wins.
* The hardware numbers are model figures from fake backends; see the README for what that means.
