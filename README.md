# qopt — a quantum circuit optimizer that says how it checked its result

[![PyPI](https://img.shields.io/pypi/v/qoptct.svg)](https://pypi.org/project/qoptct/)
[![tests](https://github.com/seglovmaksim695-creator/qopt/actions/workflows/tests.yml/badge.svg)](https://github.com/seglovmaksim695-creator/qopt/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24182059.svg)](https://doi.org/10.5281/zenodo.24182059)

> **Package name:** the project is called *qopt*, but on PyPI that name belongs to an unrelated project.
> Install and import it as **`qoptct`**: `pip install qoptct`, `import qoptct`, command `qoptct`.

qoptct makes a quantum circuit smaller (fewer two-qubit gates, less depth) and returns the result **only together with
a statement of how it was checked against your circuit**: an exact proof, a proof with a rigorous error bound, or, where
no proof is possible, a check that is clearly labelled as "not a proof". When it finds nothing better that it can prove,
you get your own circuit back, and it says so.

```bash
qoptct optimize in.qasm -o out.qasm
```

```python
from qoptct import optimize
out, report = optimize(qc)        # qc: a Qiskit QuantumCircuit
print(report)
```

```text
qoptct optimize: qaoa_10.qasm -> qaoa_10_opt.qasm
  qubits       : 10
  route        : rot optimize --best [best-pauli]
  CX gates     : 104 -> 79   (-24.0 %)
  depth        : 72 -> 45   (-37.5 %)
                 (both circuits counted the same way: rewritten to {cx, u}, a swap = 3 CX)
  status       : PROVED WITHIN EPS
                 The output equals the input up to a rigorous error bound (operator norm, up to a global phase). This is a proof of closeness, not of exact equality.
  error bound  : <= 6.69e-15   (allowed eps: 1e-9)
  cross-check  : the two circuits agree as matrices (largest entry difference 4.0e-16; a numeric sanity check, not a proof)
```

## Install

```bash
pip install qoptct              # Python 3.11+, macOS or Linux
pip install "qoptct[hw]"        # + chip models (qiskit-ibm-runtime, qiskit-aer) for --target
pip install "qoptct[qcec]"      # + MQT QCEC, used as an additional check for compiled circuits
```

Dependencies: numpy, qiskit >= 2.0, pyzx, qiskit-qasm3-import. The command `qoptct optimize` for OpenQASM files, the
Python function `optimize` for circuits and the options `--target` / `--coupling-map` are new in 0.11 (0.11.1: 2026-12-11).
What changed, and which labels of 0.10.0 were wrong, is in [`CHANGELOG.md`](CHANGELOG.md).

## Three ways to use it

**1. Command line.** Input: an OpenQASM 2 or 3 file with any standard gates; final measurements are allowed.

```bash
qoptct optimize in.qasm -o out.qasm                        # optimize the logical circuit
qoptct optimize in.qasm -o out.qasm --target ibm_torino    # compile for a chip model: layout, routing, native gates
qoptct optimize in.qasm -o out.qasm --coupling-map 0-1,1-2,2-3
qoptct optimize --help
```

Useful options: `--effort fast|default|max`, `--eps 1e-9` (largest accepted proved error), `--report r.json`,
`--require-proof` (with a target: refuse everything that is not a proof), `-q` (one line).
Exit codes: 0 result written; 2 nothing could be proved or verified; 3 input error (nothing written).

**2. Python.**

```python
from qoptct import optimize

out, report = optimize(qc)                          # QuantumCircuit in, QuantumCircuit out
out, report = optimize("in.qasm")                   # file or OpenQASM text in, OpenQASM text out
out, report = optimize(qc, target="ibm_torino")     # compiled circuit on the physical qubits of the chip model
out, report = optimize(qc, coupling_map=[(0, 1), (1, 2)])

report["status"]      # 'PROVED' | 'PROVED-WITHIN-EPS' | 'UNCHANGED' | 'NOT-PROVED' | 'CHECKED'
report.proved         # True only for PROVED and PROVED-WITHIN-EPS
report["before"], report["after"], report["bound"]
```

**3. Inside Qiskit, one line.**

```python
from qoptct.easy import pass_manager
out = pass_manager().run(qc)                        # a PassManager with the pass QoptEasyPass; proved results only

transpile(qc, backend, init_method="qoptct_easy")   # the same pass as a transpiler plugin (after installing the package)
```

Notebooks with output: [`docs/notebooks/01_quickstart.ipynb`](docs/notebooks/01_quickstart.ipynb),
[`02_files_and_command_line.ipynb`](docs/notebooks/02_files_and_command_line.ipynb),
[`03_chip_target.ipynb`](docs/notebooks/03_chip_target.ipynb).

## What the status means

| status | what it means | what it does NOT mean |
|---|---|---|
| **PROVED** | The output is equal to the input for every input state, shown by an exact method, up to a global phase. | Nothing about noise or hardware. Not that the result is the smallest possible circuit. |
| **PROVED WITHIN EPS** | A rigorous upper bound on the distance between output and input (operator norm, up to a global phase) is at most `eps` (default 1e-9). The bound is printed. | Not "exactly equal". Circuits with decimal angles can usually only get this status, with bounds around 1e-14. |
| **UNCHANGED** | Nothing better was found that could be proved. The input itself is returned. | Not a proof that the input is optimal. |
| **NOT PROVED** | Nothing could be proved (for example, the file is ambiguous). The input itself is returned; exit code 2. | Not a sign that something is wrong with your circuit. |
| **CHECKED, NOT PROVED** | Only with `--target` / `--coupling-map`: the compiled circuit passed MQT QCEC or a numeric comparison on random states. | **Not a proof.** QCEC works in floating point with a tolerance of about 1e-8. Use `--require-proof` to refuse such results. |

All statements are **up to a global phase**. That does not matter for a circuit that is run on its own; it matters if
you later use the circuit as a controlled block.

A statement about a file is a statement about the circuit that the standard reader (Qiskit) reads from that file. If a
file gives a standard gate name its own, different definition (`gate sxdg a { h a; }`), readers disagree about its
meaning; qoptct then proves nothing and compiles nothing, and says why.

## Before and after

Three circuits shipped in [`docs/examples/circuits/`](docs/examples/circuits/) (generated with MQT Bench), run with the
default settings. The table is produced by `python scripts/easy_examples.py`
([`results/measurements/U2/examples.md`](results/measurements/U2/examples.md)). CX and depth are counted the same way
for input and output (both rewritten to `{cx, u}`).

| circuit | CX before → after | depth before → after | status | proved error bound |
|---|---|---|---|---|
| `qft_8` (quantum Fourier transform, 8 qubits) | 68 → **63** | 58 → **37** | PROVED | exact (reading tolerance 9.9e-15) |
| `qaoa_10` (QAOA, 10 qubits) | 104 → **79** | 72 → **45** | PROVED WITHIN EPS | 6.7e-15 |
| `vqe_real_amp_10` (VQE ansatz, 10 qubits) | 27 → 27 | 17 → 17 | UNCHANGED | – |

The third row is there on purpose: on many circuits there is nothing to gain, and then nothing is changed. The same
holds for `ghz_8` (7 CX, unchanged). Every changed output was compared with its input once more by Qiskit's `Operator`
(equal). The separate command `qoptct check IN OUT` confirmed `qft_8`; for `qaoa_10` it answered UNKNOWN (it could not
decide either way, which is not a refutation).

The same two circuits compiled for the chip model `ibm_torino` (133 qubits, native gate CZ), compared with Qiskit
`transpile` at optimization level 3 (best of 3 seeds) inside the same run:

| circuit | two-qubit gates: qoptct / Qiskit | two-qubit depth: qoptct / Qiskit | status |
|---|---|---|---|
| `qft_8` | **75** / 93 | **45** / 61 | PROVED WITHIN EPS (1e-9) |
| `qaoa_10` | **162** / 227 | **75** / 123 | CHECKED, NOT PROVED (QCEC) |

### Larger measurements

These come from the development runs of the routes that `qoptct optimize` chooses from. They were made with the expert
commands, were accepted after an independent recount of a sample, and the raw tables are in
[`results/measurements/`](results/measurements/README.md).

* **`rot optimize --best`** (the default route), 89 circuits from MQT Bench and QASMBench on which the outputs of all
  tools could be checked: sum of CX **3158**, sum of depth **2570**; TKET (FullPeepholeOptimise) 4098 / 3425; Qiskit
  level 3 4144 / 4936; input 5240 / 5641. It has more CX than Qiskit and TKET on 2 of the 89 circuits
  (`draper_qft_adder`). Raw table: `results/measurements/T1/`.
* **`rot pauli`** (used for small rotation circuits), 22 VQE / QAOA / QNN circuits: CX / depth **1017 / 718**; Qiskit
  level 3 1829 / 897; TKET 1813 / 849. No gain on `qnn`, `vqe_real_amp`, `vqe_su2`. Slow at 20 to 100 qubits
  (8 to 47 minutes). Raw table: `results/measurements/Q2/`.
* **Chip models** (`qoptct hw`, the engine behind `--target`), 38 circuits on each of three IBM chip models: the number
  of two-qubit gates was 0.74 to 0.80 of the best competitor (median; best of 10 Qiskit level 3 seeds and TKET). A
  rigorous proof was obtained only for a part of the outputs (19 of 38 on `torino`, 10 on `kolkata`, none on the ECR
  chips); the rest are "checked, not proved". The fidelity advantage is computed from the same calibration data that
  qoptct optimizes for; an independent noisy simulation shows a smaller, still positive advantage, which shrank further
  on one chip when the noise of another calibration snapshot was used. These runs were made without the `--best`
  step that `qoptct optimize --target` adds. Raw table: `results/measurements/HW3/`.

## Honest limits

* **Not always better.** Many circuits come back unchanged. On single circuits Qiskit or TKET produce fewer CX.
  `--best` sometimes accepts a few more CX than the plain optimizer in exchange for a large cut in depth.
* **Chip results are about a model.** `--target ibm_torino` uses a calibration snapshot stored in `qiskit-ibm-runtime`.
  Nothing is sent to IBM Quantum, nothing was measured on hardware by this command, and "model fidelity" is an estimate.
  In the one real-chip experiment of the project (4 small circuits) the result was a draw.
* **Not everything is proved.** For compiled circuits a proof is found only for a part; circuits that use more than 24
  qubits of the chip cannot be checked at all and are refused. Circuits dominated by Toffoli / T gates are hard for the
  rotation prover.
* **Time.** With the default effort, on 38 circuits up to 10 qubits: median 36 s, longest 11 minutes (a busy machine);
  `--effort fast` takes seconds; `--effort max` and circuits above 20 qubits can take many minutes. With the default effort the result for a
  small rotation circuit can differ between runs on a loaded machine, because one of the searches has a time budget.
* **Gates with their own matrix are refused.** `qc.unitary(...)` / `UnitaryGate`, `PauliEvolutionGate`, a gate class with its
  own `to_matrix`, and OpenQASM 3 `pow(x) @ gate` (with `--target`) carry a matrix, and Qiskit computes with that matrix; the
  definition of such a gate -- all that `optimize` could read -- may differ from it. `optimize` stops with an error instead of
  proving something about the definition. You can optimize `qc.decompose()`; the proof is then about the decomposed circuit.
* **Gates.** `rccx`, `c3sqrtx` and other gates outside the table of the rotation optimizer are refused with a message
  (2 of 40 test circuits); decompose them first.
* **What is supported.** Unitary circuits of standard gates with final measurements. Mid-circuit measurements, resets
  and classically controlled gates are refused with a message (in Qiskit, `QoptRotPass` optimizes the unitary parts
  between them). Barriers are removed. User-defined gates are replaced by their definitions; a gate without a
  definition is refused. Circuits with free parameters and a few gates (`iswap`, `ryy`, ...) are handled by the
  plain optimizer only when they come as a `QuantumCircuit`.
* **Global phase.** Every proof is up to a global phase.
* **"Smaller" means CX count and depth** in one fixed counting basis. Other costs (T count, a specific native gate set)
  are the subject of the expert commands.

## Expert commands and the rest of the project

`qoptct optimize` is a router. The commands behind it are still there, unchanged, with all their options:

| command | what it does |
|---|---|
| `qoptct rot optimize` / `rot optimize --best` / `rot pauli` | the optimizers for circuits with arbitrary rotation angles |
| `qoptct check IN OUT` | is the output of another compiler (Qiskit, TKET, PyZX) equal to its input? PROVED / PROVED-WITHIN-EPS / REFUTED / UNKNOWN |
| `qoptct hw` | the chip compiler with all its options |
| `qoptct optimize FILE.qc` | the Clifford+T optimizer for Toffoli networks (Feynman `.qc` files; T and CX count). This is the oldest and strongest part: on 24 benchmark networks it had the fewest CX on 22 against Qiskit, TKET, PyZX and BQSKit |
| `qoptct prove`, `dyadic`, `qiskit`, `qualtran`, `projectq`, `estimate`, ... | exact provers for arithmetic circuits and for other libraries, cost estimates |

Everything about them, including all measurement tables and their caveats, is in
[`docs/REFERENCE.md`](docs/REFERENCE.md). Changes between versions, including answers of earlier versions that were
wrong: [`CHANGELOG.md`](CHANGELOG.md).

## Checking the claims yourself

```bash
git clone https://github.com/seglovmaksim695-creator/qopt.git && cd qopt
pip install -e ".[test,hw,qcec]"
python scripts/easy_examples.py            # the before / after table above
python scripts/check_measurements.py       # recomputes the tables of docs/REFERENCE.md from the raw files
pytest -q -m "not slow" tests/test_easy.py # tests of the easy command
```

## Citation, license

See `CITATION.cff`. Apache-2.0 (`LICENSE`, `NOTICE`). Benchmarks: Feynman repository (M. Amy), MQT Bench, QASMBench.
Logical AND construction: C. Gidney, Quantum 2, 74 (2018). Sum-over-paths verification: M. Amy, arXiv:1805.06908.
