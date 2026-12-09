# qopt — a circuit optimizer in which every result is proved or honestly labelled

[![PyPI](https://img.shields.io/pypi/v/qoptct.svg)](https://pypi.org/project/qoptct/)
[![tests](https://github.com/seglovmaksim695-creator/qopt/actions/workflows/tests.yml/badge.svg)](https://github.com/seglovmaksim695-creator/qopt/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24182059.svg)](https://doi.org/10.5281/zenodo.24182059)

> **Package name:** the project is called *qopt*, but on PyPI the name `qopt` belongs to an unrelated project.
> The package is installed and imported as **`qoptct`**: `pip install qoptct`, `import qoptct`, command `qoptct`.
> **Version 0.10.0 (2026-12-07).** What changed since 0.8.0, and which answers of 0.8.0 were wrong, is in [`CHANGELOG.md`](CHANGELOG.md).

## What qoptct does

* **Clifford+T circuits given as Toffoli networks** (Feynman `.qc`): fewer CX and T gates (`qoptct optimize`), in a unitary mode and in
  measurement-based modes. This is where it is strongest (see "Measured results").
* **Circuits with arbitrary rotation angles** (OpenQASM 2/3, Qiskit circuits; VQE, QAOA, QFT, chemistry): `qoptct rot optimize`,
  `rot pauli`, and a Qiskit pass `QoptRotPass`. Gains are smaller and depend on the circuit family (see "Limitations").
* **A checker for other compilers:** `qoptct check IN OUT` answers whether the output of Qiskit, TKET, PyZX, ... is equal to its input.
* **Compilation for noisy IBM-like chips** (`qoptct hw`, experimental): better by a *model* of the chip, not measured on hardware.
* **Exact provers** for circuits of other libraries (Qiskit adders, ProjectQ, Qualtran blocks, cryptographic building blocks): described
  further below.

**What is different from other optimizers:** a result is returned only after it was checked against the input, and the report says
*how* (a label, table below). Only labels that start with `proved-` are proofs. Everything else is called a check, and there is a flag
(`--require-proof`) that refuses it. When nothing better is found or nothing can be checked, the input is written back, and the label says so.
All proofs are about equality **up to a global phase** (the report field `up_to_global_phase`); this does not matter for a circuit run on its
own, but it does when the circuit is used under a control.

## Quick start

```bash
pip install qoptct          # Python 3.11+; macOS or Linux. Optional extras: see "Installation"
```

**1. A Toffoli network (`.qc`) from the command line.** `bench_qc/tof_3.qc` is in the repository; the example script writes its own copy.

```bash
qoptct optimize bench_qc/tof_3.qc -o tof_3_opt.qc --fast --report report.json --require-proof
qoptct prove tof_3_opt.qc bench_qc/tof_3.qc          # independent exact proof of the written file; exit code 0 = PROVED
```

On `tof_3` this gives 12 CX / 15 T instead of 18 / 21, label `proved-exact` (script: `docs/examples/example1_qc_optimize.py`).

**2. A circuit with rotation angles (OpenQASM).**

```bash
qoptct rot optimize in.qasm -o out.qasm --report r.json    # merge rotations, cancel, fewer CX; output proved or the input is written (exit 2)
qoptct rot pauli    in.qasm -o out.qasm --pauli-budget 120 # VQE / QAOA style circuits: re-synthesis of Pauli rotations (slower; up to minutes)
qoptct check in.qasm other_compiler_out.qasm --eps 1e-10   # is another compiler's output equal to its input?
```

Script: `docs/examples/example2_rotations.py`. For OpenQASM 3 the standard reader `qiskit-qasm3-import` is required (installed with qoptct).

**3. Inside Qiskit.**

```python
from qiskit import QuantumCircuit, transpile
qc = QuantumCircuit(5); qc.ccx(0, 1, 4); qc.ccx(2, 4, 3); qc.ccx(0, 1, 4)
basis = ["h", "x", "z", "s", "sdg", "t", "tdg", "cx"]
out = transpile(qc, basis_gates=basis, optimization_level=3, init_method="qoptct", optimization_method="qoptct")
```

On this circuit the Qiskit level 3 result has 18 CX, the one with qoptct 12 CX. A part of a circuit is replaced only if the replacement is
proved equal and strictly cheaper. For circuits with rotations use `from qoptct.qiskit_qopt import QoptRotPass`. Script:
`docs/examples/example3_qiskit_plugin.py`. All three scripts were run in a fresh virtual environment with the built wheel.

## Verification labels: what they mean and what they do not mean

| label | where | it means | it does NOT mean |
|---|---|---|---|
| `proved-exact` | `optimize`, `prove`, Qiskit plugin, `rot *`, `check` (status `PROVED`) | The output is equal to the input for every input state, shown by an exact method (path sum over exact numbers, Pauli-frame normal form), up to a global phase. For OpenQASM files: for the circuit **as Qiskit reads the file**; angles are exact in our reading, and the report field `reader_discrepancy` bounds how far Qiskit's float reading is (at most 1e-9 rad in total for `fold` / `optimize`) | Not a certificate that an independent tool can re-check; not a statement about noise or hardware; not about the global phase unless the report says so; not that the input is a "good" circuit |
| `proved-zx` | `optimize` | PyZX (ZX calculus) shows equality | We trust PyZX's implementation; same global-phase remark |
| `proved-within-eps` (status `PROVED-WITHIN-EPS`) | `rot check`, `rot synth`, `rot optimize --blocks`, `QoptRotPass`, `check` | An exact twin of the circuit is proved equal to the reference, and a rigorous bound of the distance between the circuit and its twin (operator norm, minimum over a global phase) is at most eps; the bound is in the report (`epsilon`) | Not "exactly equal". Not an error budget for noise. A float angle such as `rz(pi/4)` is never exactly pi/4 for Qiskit, so many float circuits can only get this label |
| `checked-qcec` | `qoptct hw` | MQT QCEC says "equivalent" with the qubit layout and the output permutation, up to 12 used qubits | **Not a proof**: QCEC computes in floating point with a tolerance of about 1e-8; an audit got "equivalent" for one extra `rz(1e-8)` |
| `checked-numeric` | `optimize` (without `--require-proof`), `qoptct hw` | Random states (or a floating-point comparison of the matrices) agree up to a tolerance | **Not a proof**: an error below the tolerance, or one that random states do not see, is not found. The optimizer's check uses 2 random states, tolerance 1e-11; the hardware check 4 random product states, infidelity 1e-12, at most 24 qubits |
| `unverified` | `qoptct hw` | Nothing could be checked, or QCEC and the numerical check disagree | Such a result is not written (exit code 3) unless `--allow-unverified` |
| `input-returned` | `optimize` | Nothing better was found or nothing could be checked; the input itself is written | The input is not "proved optimal" |
| status `REFUTED` / `UNKNOWN` | `prove`, `check` | REFUTED: a counterexample exists. UNKNOWN: neither proved nor refuted (time, width, unsupported input) | UNKNOWN is not a hint that the circuits are equal |

`--require-proof` accepts `proved-*` only, in every mode. In the default `optimize` mode, without it, a result that passed only the numerical
check is still returned, labelled `checked-numeric` (this happens when the exact prover and PyZX give no answer in time, mostly above 10
qubits).

## Measured results

Everything below was measured by the project's own scripts and accepted after a sample was recounted independently; raw tables are in
[`results/measurements/`](results/measurements/README.md) and `python scripts/check_measurements.py` recomputes the numbers from them.
Outputs of other tools that could not be checked against their input are excluded from the sums (6 Qiskit O3 and 18 TKET outputs on the 141
rotation circuits differed from their input). Times come from a busy Mac and are only indicative. We lose or tie in several places;
those rows are in the table too.

| circuit family | tools | result (sum of CX unless stated) | file |
|---|---|---|---|
| 24 Toffoli networks (Amy set), 0.8 | qoptct against the best of Qiskit, TKET, PyZX, BQSKit | qoptct had the fewest CX on 22 of 24 circuits (median 32 % fewer than the best other tool); T about equal to the best. 0.8 did not read circuits with arbitrary rotations: 58 of the 103 general circuits in that run | `B1/results.csv` |
| 23 Amy circuits, `--fast` against default mode | qoptct `--fast`, default, Qiskit level 3 | default 1855 CX / 1683 T in 698 s CPU; `--fast` 1933 CX / 1687 T in 141 s CPU (4.2 % more CX, about 5 times faster); Qiskit level 3 2861 CX / 3076 T. All outputs proved (`proved-exact`) | `F2/amy_table.md` |
| 42 QASMBench circuits | input / `rot optimize` / `rot optimize --blocks` / Qiskit O3 / TKET | 2423 / 2265 / **1340** / 1399 / 1365. Plain `rot optimize` is **worse** than Qiskit O3 and TKET here; `--blocks` is better on CX only: arbitrary rotations 2454 (O3 1680) and depth 2572 (O3 2293) are worse | `R6/summary.md` |
| 48 MQT Bench circuits | same | 3185 / 3127 / **3083** / 3113 / 3101 (small differences); rotations: `rot optimize` 1647 (O3 2079, TKET 1872), T-like gates 10 (O3 650) | `R6/summary.md` |
| 28 VQE / QAOA / QNN circuits | input / `rot pauli` / Qiskit O3 / Litinski + O3 (checked by all but TKET) | 1908 / **993** / 1890 / 5557. `rot pauli` has fewer CX than O3 on 12 circuits, equal on 16, more on 0. No gain on QNN, `vqe_real_amp`, `vqe_su2`; depth can grow (qaoa_30: 207 to 684); up to 313 s per circuit; rotation count does not change | `R7/summary.md` |
| 18 of these, with TKET | `rot pauli` / TKET | 763 / 1506 | `R7/summary.md` |
| 327 outputs of Qiskit O1-O3, TKET, PyZX | `qoptct check`, eps 1e-12, 30 s each | 105 PROVED, 163 PROVED-WITHIN-EPS, 6 REFUTED, 53 UNKNOWN; median 0.04 s | `V12/tables.md` |
| 28 circuits on three fake IBM chips | `qoptct hw` (scouting run) against the best of 10 Qiskit O3 seeds and TKET, by the model fidelity that `qoptct hw` itself maximises | wins / ties / losses: 27/1/0 (torino), 28/0/0 (sherbrooke), 23/1/4 (kolkata); a prototype relocation gave 24/4/0 on kolkata. A later run gave the competitors the same region polish and the advantage shrank; those numbers were not independently recounted and are not repeated here | `HW1/tables.md` |

Reading the table honestly: the Toffoli-network results (Amy set) are the strong ones, and they are the only ones with a head-to-head
win over the best other tool by a wide margin. On circuits with free rotation angles qoptct is on par with Qiskit O3 and TKET in general and
better on selected families (VQE with entangling layers, some QASMBench circuits with `--blocks`). The hardware rows measure a model, and the one
real-chip experiment (4 small circuits, ibm_kingston) was a draw by its pre-set criterion (see "Check on a real chip" below).
The full table of 23 benchmarks in three cost models and the comparison with nine tools are further below
([`results/TABLE.md`](results/TABLE.md), [`results/COMPARISON.md`](results/COMPARISON.md)).

## Installation

```bash
pip install qoptct              # Python 3.11+, macOS or Linux; provides the `qoptct` command and the Qiskit plugin
pip install "qoptct[net]"       # optional: + PyTorch for the neural mode --net
pip install "qoptct[qcec]"      # optional: + MQT QCEC as an extra equivalence checker for unitary circuits
pip install "qoptct[qualtran]"  # optional: + Qualtran 0.7.0 and z3-solver for `qoptct qualtran` and `qoptct auto`
pip install "qoptct[projectq]"  # optional: + ProjectQ 0.8.0 for `qoptct projectq`
```

Dependencies: numpy, qiskit ≥ 2.0, pyzx, qiskit-qasm3-import (the standard reader of OpenQASM 3, needed for PROVED on OpenQASM 3 files). PyTorch is needed only for `--net`; without it every other mode works
and `--net` stops with a message that says what to install.

From the repository (to run the tests, the benchmarks and the scripts):

```bash
git clone https://github.com/seglovmaksim695-creator/qopt.git && cd qopt
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt                      # exact versions used for the results (incl. torch)
pip install -e ".[test]"
pytest -q -m "not slow" tests                        # about 2000 tests; the whole suite incl. slow end-to-end runs takes much longer
```

`requirements-lock.txt` pins the full environment used for testing. Caches are written to `$QOPT_CACHE`
(default `~/.cache/qopt`).

## Usage

```bash
qoptct optimize bench_qc/tof_3.qc -o tof_3_opt.qc                          # unitary, minimum CX (default --mode cx)
qoptct optimize bench_qc/tof_3.qc -o tof_3_opt.qc --net --post             # + neural block resynthesis + CX post-pass
qoptct optimize bench_qc/tof_3.qc -o tof_3.qasm --mode balanced            # fewer T, CX <= 1.5x unitary CX
qoptct optimize bench_qc/mod_red_21.qc -o m.qasm --mode t --clean          # minimum T, clean-ancilla model
qoptct optimize X.qc --report report.json                                  # JSON report (also printed to stdout)
qoptct optimize X.qc -o x.qasm --mode t --prove                            # + exact proof of the written result
qoptct prove x.qasm X.qc                                                   # exact proof of any output against its input
```

Python: `import qoptct; names, ref, best, how = qoptct.optimize("X.qc")`.

| option | meaning |
|---|---|
| `--mode cx` (default) | unitary output, minimum CX; checked against the input (report field `verification`), otherwise the input is returned. Written as `.qc`, or as OpenQASM 3 if the `-o` file name ends in `.qasm` |
| `--fast` | the fast unitary search of 0.10 (see "Speed modes"): the same output for the same input on any machine load (unless an emergency wall-clock cap fires, e.g. the process is suspended for longer than 6 x the budget; the report then says `fast.reproducible: false`) |
| `--fast-sec S` | work budget of `--fast` (default 8 model seconds; not the wall clock) |
| `--fast-clock` | `--fast` with the budget counted by the wall clock (0.8-dev behaviour: the result depends on the load) |
| `--mode balanced` | measurement-based output (OpenQASM 3) with lower T and CX ≤ `--cx-factor` (1.5) × unitary CX, if one is found and verified |
| `--mode t` | lowest T found (measurement-based), CX may grow |
| `--clean` | clean-ancilla model (see below) for the measurement-based modes |
| `--net` | neural block resynthesis (models in `qoptct/models/`; needs `pip install "qoptct[net]"`) |
| `--post` | CX post-pass on H-free regions (slow) |
| `--meas` | older Gidney transformation (clean-ancilla model), kept for compatibility |
| `--tgad`, `--vartodd` | Hadamard gadgets + TODD; `--vartodd` also tries an external VarTODD binary given by `QOPT_VARTODD_BIN` |
| `--prove` | prove the written result exactly with `qoptct.verify` (also for unitary results); the status is in the report |
| `--no-arith`, `--no-bandc`, `--no-gf2m`, `--no-cxpass` | switch off one optional module (see below) |
| `--no-contrib` | switch off all optional modules (0.3 behaviour) |
| `--budget S` | total seconds for all optional-module stages (default 1500; 0 = unlimited) |
| `--time-limit S` | overall seconds of a run (default 3600; 0 = none): all searches — the unitary portfolio, its proofs, the module stages and the measurement-based searches — stop there and the best result checked so far is written (in the worst case the input itself). Only the final check of a written measurement-based result (or `--prove`) may follow: usually under a minute, at most ~15 min |
| `--and-sec S` | seconds for the variant search of the logical-AND compiler in balanced/t modes (default 1800; 0 = unlimited) |
| `--contrib-sec S`, `--source-sec NAME=S` | time limit of one module call (default 240 s; `bandc` gets more on large circuits) |
| `--require-proof` | accept only results with a proof (`proved-exact` / `proved-zx`) in every mode (unitary, `--fast`, module and measurement-based results, `--net`, `--post`); otherwise the input is returned. `$QOPT_REQUIRE_PROOF=1` |
| `--keep-temp` | keep the work directory with the intermediate files of the stages (path in the report: `temp_dir`) |

Measurement-based outputs are written only if they pass the checks described below; otherwise the unitary result is
written. The JSON report (`final`) says which candidate was used, how it was checked and its T/CX/qubit counts
(`final.file`: `qc` or `openqasm3`; `search_seconds`: time until the searches ended). The written OpenQASM 3 is
readable by `qiskit.qasm3.loads` (with `qiskit-qasm3-import`): conditions are single measured bits or their negation,
possibly nested. Where a stage produced an XOR (`^`) or AND (`&&`) condition, the result is rewritten — the condition
is computed into an idle measured qubit and measured once more (same T and CX, one more measurement), or the
correction is repeated per term — and proven again; `final.qiskit_rewrite` gives the counts before and after. If no
rewritten form can be proven, the previous readable result is written. Intermediate files are kept in a private
temporary directory (removed at the end unless `--keep-temp`), and `-o` is written atomically (temporary file +
rename), so it never holds a partial or intermediate circuit.

Exit codes of `qoptct optimize`: 0 — a result was written; 3 — usage or input error (missing or unreadable file,
malformed circuit, unknown gate, undeclared wire, missing output directory), reported as one `error: ...` line on
stderr. `qoptct prove`: 0 PROVED, 1 REFUTED, 2 UNKNOWN, 3 usage or input error (an input error is never reported as
REFUTED). `python -m qoptct.verify` uses the same codes.

## Speed modes (new in 0.10)

| mode | what it does | 23 Amy benchmarks (`bench_qc`), sum | when to use it |
|---|---|---|---|
| `--fast` | a cheap subset of the portfolio (best gain per second first), the exact prover first, no CX post-pass; budget `--fast-sec 8` in *work* seconds, so the same input gives the same output (byte for byte) on an idle and on a loaded machine (emergency wall-clock cap: 6 x the budget; if it fires, `fast.reproducible: false`) | CX 1933, T 1687, 141 s CPU in total (at most ~35 s per circuit on a loaded Mac) | default for the Qiskit plugin and for interactive use |
| default (`--mode cx`) | all 13 programs of the portfolio (120 s each at most), the exact prover, then the CX post-pass | CX 1855, T 1683, 698 s CPU | when time does not matter |
| `--deep` | not implemented in 0.10 (planned: the default mode with the programs in parallel and repetition until no gain) | - | - |
| `--fast --fast-clock` | `--fast` with the budget counted by the wall clock (the result depends on the load) | CX 1951, T 1687, 113 s | only to reproduce 0.8-dev numbers |
| Qiskit `optimization_level=3` (for comparison) | `transpile` to Clifford+T | CX 2861, T 3076 | - |

Every one of these 23 results was checked against its input independently of qoptct (Qiskit `Operator` up to 12 qubits, MQT QCEC
or `qoptct prove` above) and carries the label `proved-exact` in its report. The numbers come from [`results/measurements/F2/amy_table.md`](results/measurements/F2/amy_table.md) (recomputed by `scripts/check_measurements.py`); times are CPU
seconds on a busy 10-core Mac and vary by about 15 %; the CX and T counts of `--fast` do not vary. `--fast` is not better than the default mode:
it gives up 4.2 % of CX (and nothing in T) for a run about 5 times shorter; on one circuit (`qcla_com_7`) 9 CX more, on `mod5_4` 3 CX more.
Above ~100 qubits and 10^4 gates neither mode may be able to prove a result; then the input is returned (`verification: input-returned`).

## Optional modules and exact proofs (new in 0.4)

All modules are part of the package; each one can be switched off, and none of them can break a run: every call
runs in a child process with a hard time limit, an error or a timeout only skips the module, and **every circuit a
module returns is checked again by the core** before it is compared with the other candidates.

| module | what it does | used in |
|---|---|---|
| `qoptct.contrib.arith` | recognizes classical arithmetic (adders, comparators, addition mod 2^n−1, hidden weighted bit) by its truth table and rebuilds it on logical ANDs | `--mode balanced`, `--mode t` |
| `qoptct.contrib.bandc` | logical-AND compiler for large classical circuits (hundreds to 1600 wires) with exact wire-value tracking | `--mode balanced`, `--mode t` |
| `qoptct.contrib.gf2m` | GF(2^m) multipliers from low-rank bilinear decompositions (tables shipped with the package) | `--mode balanced`, `--mode t` |
| `qoptct.contrib.cxpass` | CX post-pass: block re-synthesis of CX/phase regions, merged and XOR-conditioned corrections | all modes |
| `qoptct.verify` | exact prover and fast checkers (below) | checks of all measurement-based results |

How a candidate is accepted:

* ≤ 22 qubits in total: the state-vector checker (30 random inputs), then the exact proof; if the proof does not
  finish in time, a stronger sampled check with 64–256 random inputs and freshly sampled measurement outcomes.
* > 22 qubits: the exact proof; if it ends UNKNOWN (time or width), the sparse-state / path-sum sampled checks of
  `qoptct.verify` (not a proof; the report says so). `--require-proof` accepts only proven results.
* A REFUTED result is never written; the optimizer falls back to the proven unitary result.

`qoptct prove CIRCUIT REF.qc [--clean] [--budget S]` proves that an output (OpenQASM 3 as written by qoptct, or a
`.qc` file) implements the input in the unitary, strict or clean model. It prints JSON and exits with 0 (PROVED),
1 (REFUTED), 2 (UNKNOWN) or 3 (usage or input error). The proof covers every basis input and every combination of measurement outcomes
(sum-over-paths normal form or a trace miter over Z[ω]); unitary circuits can also be handed to MQT QCEC when
`qoptct[qcec]` is installed. From Python:

```python
from qoptct.verify import prove, check_dense, check_sparse, quick_check
r = prove("x.qasm", "X.qc", clean=False, budget_sec=120)    # {"status": "PROVED"|"REFUTED"|"UNKNOWN", "method", "detail", ...}
```

The prover runs in its own process (`python -m qoptct.verify._worker`), so it can be called from scripts without an
`if __name__ == "__main__":` guard and from the Qiskit plugin. `QoptPass(cxpass=True)` also applies the CX post-pass
to every optimized run (a post-pass result is used only if it is proven equal again).

### What PROVED means for an OpenQASM file (0.10)

`qoptct prove`, `kprove`, `aprove`, `dyadic prove` and `rot fold` say PROVED only about **the content of the file named on
the command line, read the way Qiskit reads it** (`qiskit.qasm3` / `qiskit.qasm2`; for angle-free files with conditions such as
`c[0] ^ c[1] && c[2]`, which Qiskit does not read, the reference parser of the OpenQASM project, `openqasm3`). Each command reads
the file once; the standard-reading check (`qoptct.stdgate`) and the prover work on exactly that text. A path is always a file,
whatever characters its name has.

Angles: our reading is exact; Qiskit's is a float. The check accepts the two readings only if the **sum over all angles of the
circuit** of |our angle − Qiskit's angle| (modulo 2π) is at most 1e-9 rad — one tolerance for the whole circuit, not per gate.
PROVED therefore means: the circuit Qiskit reads from the file and the proved circuit differ by at most 1e-9 in operator norm
(up to the global phase, unless the report says the phase was checked too); for circuits without angles they are the same circuit.
Every report of `rot fold` and `dyadic prove` carries `reader_discrepancy`: a strict upper bound (radians) of that
difference for the file(s) of the answer (`qoptct prove` / `kprove` read only angle-free gates: the difference is 0 there). **The ordinary PROVED allows it up to 1e-9 per circuit; the eps status does not** (next section).

The answer is UNKNOWN / NOT PROVED (never PROVED), with the reason, when:
* an angle expression has a number or an intermediate value above 2^20, a function (sin, cos, sqrt, exp, ...), a division by π
  or by a parameter, `%`, a non-integer power, or an unknown name;
* Qiskit cannot read the file (except the angle-free subset above), or reads a different circuit, or the angle differences add
  up to more than 1e-9 rad;
* the two readings have a different gate structure and the circuit has measurements, conditions or more than 10 qubits
  (otherwise the matrices are compared: the operator norm of the difference, after aligning the global phase where the phase is
  not checked, is at most 1e-9; not a per-entry tolerance);
* `dyadic prove --exact-phase` on OpenQASM 2 or with U / u3 / u2 (their global phase differs between the standard and Qiskit).

A file the command cannot read at all (for example OpenQASM 2 with `qreg` for `kprove`) is an input error, exit code 3.

What is not covered by this check: `qoptct qiskit ...` proves Qiskit objects through its own translation (checked against Qiskit
`Operator` on small sizes, no OpenQASM text is involved); the readers of the `exact2` and `algebra` engines accept only a stricter
language than the checked one; `qoptct compose` reads its own strict line format of AND / ERASE gadgets. From Python, a `str` is
always a path, also for `qoptct.verify.prove`, `check_dense` and `check_sparse` (a text that is not a file is an error, never
read as text); pass text as `qoptct.qsource.QasmText(text)` (`qoptct.verify.prove_text(text, ...)` does the same for `prove`).

`qoptct kprove CIRCUIT.qasm REF.qc [--clean] [--budget S] [--engine auto|bdd|anf|sample|exact2] [--max-mb MB] [--json]`
(new in 0.5) is an exact prover for large
circuits with a *classical* reference (arithmetic, table lookups, S-boxes): the same sum-over-paths with symbolic
measurement outcomes, but wire functions are BDDs, so adders of thousands of bits are proved in seconds. Exit codes
as above (2 also for SAMPLED, a sampled check that is not a proof). The BDD engine stops with UNKNOWN when the memory
it uses during the call (growth of the resident set) exceeds `--max-mb` / `kprove(max_mb=...)` / `$KPROVE_MAX_MB`
(default 900 MB); multiplications and reductions modulo general primes usually do. In the default mode
`--engine auto` the run then continues with the ANF engine, which runs in a separate process and is not limited by
this budget, and with a sampled check, so the result is then usually SAMPLED (exit code 2). `--engine bdd` uses only
the BDD engine and keeps the whole call within the budget. For circuits whose wires stay of GF(2)
degree ≤ 2 (GF(2^m) multipliers) the engine `exact2` decides exactly at any size from the inputs of Hamming weight
≤ 2; `auto` tries it first when the reference is bilinear.
From Python: `from qoptct.verify.kprove import kprove; kprove("c.qasm", "ref.qc", clean=True, max_mb=1500)`.

`qoptct aprove CIRCUIT.qasm SPEC.json [--budget S] [--json]` (new in 0.6; the same engine is
`qoptct kprove CIRCUIT.qasm SPEC.json --engine algebra`) is a word-level algebraic prover for the integer arithmetic
that BDDs cannot handle: multipliers, squarers, reductions modulo special primes, and their compositions, built from
logical ANDs with measurement-based erasure. The specification is a JSON file with input words, output words and
integer claims, for example
`{"inputs": {"x": {"range": [0, 256]}, "y": {"range": [256, 512]}}, "outputs": {"out": {"range": [512, 1024]}},
"claims": ["out == x*y"], "garbage": []}`.
PROVED means: for every basis input and every combination of measurement outcomes the circuit computes a classical
function for which the claims hold, the input wires are unchanged, all other wires end in |0> (garbage wires: any
classical function), and no branch has an input-dependent phase. `multiply` / `square` at n = 256 with Karatsuba
levels 0..3 take 4-9 s and at most 0.8 GB; the fold reductions take under a second; a full multiplication modulo
Curve25519 / secp256k1 / P-256 takes 9-18 s (`python scripts/algebra_proofs.py proofs`). The prover is not a general
equivalence checker: circuits that are not carry-chain arithmetic end in UNKNOWN (exit code 2) or, when they use
gates outside its strict language, in an input error (exit code 3); a few correct Karatsuba circuits on very narrow
or odd-width leaves are also left UNKNOWN. At n = 256 the following is proved: multiplication and squaring (Karatsuba levels 0..3), the fold reductions for
Curve25519, secp256k1, P-256, P-384, P-521 and whole modular multiplications for three of them. Left UNKNOWN: squaring
with Karatsuba level >= 2 on odd or very narrow widths, `square(256, 3, legacy=True)`, and every circuit that is not
carry-chain arithmetic (controlled swaps, general Boolean logic; e.g. the Kaliski inversion, see `qoptct compose`).
From Python:
`from qoptct.verify.algebra import aprove, spec_mulsq; c = multiply(256, 3); aprove(c.to_qasm(), spec_mulsq(c))`.

`qoptct compose` (new in 0.6; `python -m qoptct.verify.compose`) proves the Kaliski inversion `kaliski_inverse` at
n = 256 (secp256k1, P-256, a random 256-bit prime; generic and special reduction; forward and clean; Curve25519, P-384 and
P-521 in the clean mode with special reduction) on the real OpenQASM text (250-520 MB), 40-250 s and about 0.5 GB per circuit: PROVED for every
x in [1, p) and every combination of measurement outcomes. The proof has layers, and they are not equally strong:
the 2 061-2 302 segments of the circuit are checked against their contracts on BDDs, and the gadget lemmas are exact
arithmetic, all by machine; the lemmas about the integer algorithm (bounds, parity, the invariant u*s + v*r = p) are
checked by Z3 for all n and p (`pip install "qoptct[z3]"`, needs the `z3` binary); the gluing of segments and of the Z3 formulation to the
contracts is a written argument (`qoptct/verify/compose/PROOF.md`), not machine-checked. Only the default
construction (`legacy=False`) is covered.

Limits of these proofs (after an independent audit of the provers): garbage registers (the upper half of a product, the
quotient, Karatsuba garbage) are not specified, such products are "with garbage"; the `clean` variant was not proved by
`aprove` at n = 256 (only up to n = 64; the clean Kaliski inversion at n = 256 is proved by `qoptct compose`). The Kaliski
statement is for x in [1, p) and prime p: x = 0 and x >= p are not covered; the primality of the named curves is a known
fact, for any other p < 2^64 it is checked deterministically and for larger p by a probabilistic test, and the result is
marked (`p_primality`); a composite p gives ERROR. The provers give no certificate for an independent checker. The audit
found false PROVED results on three classes of specially constructed circuits (a flaw in the mirror lemma, a virtual
carry treated as a bit, negative wire indices in the lifter); they are fixed and the audit examples are regression tests
(`tests/data/audit`). Some correct circuits with a virtual carry may now end in UNKNOWN (conservative).

## Qiskit plugin

`pip install qoptct` registers two stage plugins for the Qiskit transpiler, both named `qoptct`:

* `optimization_method="qoptct"` — Qiskit's own optimization stage of the chosen level, then `QoptPass` on the
  Clifford+T parts of the (already translated and routed) circuit;
* `init_method="qoptct"` (optional, recommended for Toffoli circuits) — `QoptPass` on the circuit as written,
  while the Toffolis are still Toffolis, before Qiskit's own init stage. Most of the savings come from here.

```python
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Operator

qc = QuantumCircuit(5)                                                 # tof_3 from bench_qc/
qc.ccx(0, 1, 4); qc.ccx(2, 4, 3); qc.ccx(0, 1, 4)

basis = ["h", "x", "z", "s", "sdg", "t", "tdg", "cx"]                 # Clifford+T
plain = transpile(qc, basis_gates=basis, optimization_level=3)
ours = transpile(qc, basis_gates=basis, optimization_level=3,
                 init_method="qoptct", optimization_method="qoptct")
print(plain.count_ops(), ours.count_ops())
assert Operator(ours).equiv(Operator(qc))                              # same operator up to a global phase
```

CX/T after `transpile` with a Clifford+T basis (Qiskit 2.6.2, levels 1–3 gave the same numbers):

| circuit | Qiskit level 3 | `optimization_method="qoptct"` | `+ init_method="qoptct"` |
|---|---|---|---|
| tof_3 | 18 / 19 | 16 / 15 | 12 / 15 |
| mod5_4 | 28 / 22 | 25 / 16 | 11 / 8 |
| barenco_tof_3 | 24 / 24 | 20 / 16 | 16 / 16 |

A part of the circuit is replaced only if the new version is **proven** equal (`QoptPass(require_proof=True)`, the default;
`QoptPass.last["verification"]` is `proved-exact` or `proved-zx`; with `require_proof=False` a result that passed only a
numerical check is replaced too and is labelled `checked-numeric`; the plugin uses the `--fast` search
(`QoptPass(fast=False)` for the slow default mode) and hands the original part to the exact prover, which is what makes the
proof take a fraction of a second), strictly cheaper (CX, then T),
and uses only gates and qubit pairs allowed by the basis / coupling map / target; everything else
(measurements, rotations, other gates) is left as it is. With a coupling map, compare with
`Operator.from_circuit(out)`. On circuits with up to 10 qubits per part the global phase is kept exactly.
The "strictly cheaper" rule holds for each replaced part; the later stages of `transpile` (for example the
synthesis of rotations) can still change the totals, so on circuits with rotations compare the final counts
with and without the plugin.

The pass can also be used directly:

```python
from qiskit.transpiler import PassManager
from qoptct.qiskit_qopt import QoptPass
p = QoptPass(); out = PassManager([p]).run(qc); print(p.last)   # runs, replaced, CX/T before and after
```

`QoptMeasPass(ancillas=[...])` is the measurement-based variant (logical AND, needs qubits known to start in |0>).

## Compiling for noisy hardware: `qoptct hw` (new in 0.6, experimental)

`qoptct hw` compiles a unitary circuit for an IBM-like device (heavy-hex coupling, native CZ or ECR + RZ, SX, X) and
minimizes what matters on NISQ hardware: the number of two-qubit gates after routing, the depth, and the expected
fidelity computed from the calibration data of the backend.

```
pip install "qoptct[hw]"                      # qiskit-ibm-runtime (fake backends = calibration snapshots), qiskit-aer
qoptct hw --backend fake_torino in.qasm -o out.qasm --report out.json
```
```python
from qoptct.hw import compile_hw
r = compile_hw(qc, "fake_torino")                    # fast mode (default); mode="deep" for the slow search
r.verification                                        # proved-within-eps | checked-qcec | checked-numeric | unverified
r.circuit, r.init_map, r.final_map, r.metrics["twoq"], r.metrics["fid"], r.strategy, r.verified
```

It is a portfolio; the candidate with the best expected fidelity that passes the equivalence check is returned:
Qiskit `optimization_level=3` (one run per seed, always included, so the result is never worse than Qiskit by the
metric used), qoptct's proven CX/T optimization of the logical circuit followed by Qiskit, and the qoptct router
(`qoptct/hw/router.py`) with and without the logical optimization. The router is SABRE-like with four additions:
commutation-aware dependencies (all gates that may legally come next are in the front layer), exact SWAP cost
(a SWAP next to a gate on the same pair is merged with it; the cost is taken from the KAK decomposition of the
merged block: +0, +1 or +3 native gates), "floating" blocks (a block stays mergeable while only gates that commute
with it pass over its wires) and a mirror rule (right after a gate, swap its pair if that helps), plus line layouts on
low-error paths and a final move of the used region to the best-calibrated isomorphic region of the device.
Every returned circuit is checked against the input with the qubit maps taken into account (formal QCEC check up to
12 used qubits, otherwise a state-vector test on random product states up to 26 used qubits; labels below). Nothing is ever submitted to IBM; `scripts/hw_real_run.py` prepares one
short real run and refuses to submit without `--submit` and `QOPT_ALLOW_REAL=1`.

The portfolio keeps the Qiskit candidate wherever the qoptct one is worse by the metric, so the result is never worse
than Qiskit level 3 by that metric. All fidelity numbers are model estimates from the chip model and a calibration
snapshot (fake backends); only the small real-chip check below was measured. Check against real runs: on 8 real IBM jobs (ibm_fez, ibm_marrakesh; 286 result rows, one calibration snapshot per chip) the calibration estimate understated the error by a factor of about 1.6 (1.6-1.7 for the models compared). As a tool for a preliminary choice between variants it is useful: it ordered 93.7 % of the distinguishable pairs correctly (100 % on Fez, 76.4 % on Marrakesh, where only 6 tasks were available). The absolute fidelity numbers must not be trusted. A fitted correction factor exists but did not pass the accuracy criterion and is not built into the code.

### Hardware mode in 0.10: what "better" means, and how it is checked

**Default is the fast mode** (`qoptct hw IN.qasm`, `compile_hw(qc, backend)`): a reproducible work budget instead of the clock
(Qiskit O3 on 3 seeds, a router search of 4 model seconds per logical variant, qoptct's logical step in its own fast mode). The same input gives the same circuit
(`HwResult.reproducible`, `reproducible: true` in the report); an emergency wall-clock cap (router, region search, logical step)
sets it to `false`. `--deep` (`mode="deep"`) keeps the old wall-clock budgets (5 seeds, 20 s per variant, 60 s logical step).

**Every result is checked, and the label says how.** The returned circuit is compared with the input *with the qubit layout and the
output permutation* (ancilla qubits that carry no logical qubit must start and end in |0>):

| label (`HwResult.verification`) | meaning |
|---|---|
| `proved-within-eps` | **A proof** (HW3): the compiled circuit and the logical circuit followed by the swap network of the output permutation are compared as full unitaries by `qoptct.rot.epsilon` (the checker of `rot check`): operator-norm distance at most 1e-9 up to a global phase, by interval arithmetic, standard-reader discrepancy included. Up to 16 used qubits (routing ancillas allowed: the pairing of the unused qubits is found by simulation, a wrong guess can only make the proof fail). Often **no answer** (Toffoli / T-heavy arithmetic circuits, more than 16 qubits with ancillas); then the labels below are used |
| `checked-qcec` | MQT QCEC (decision diagrams / ZX) says equivalent, up to a global phase, up to 12 used qubits; ECR/CZ/SX/RZ are first rewritten exactly to {u, cx, swap}, because QCEC does not know ECR. **Not a proof**: QCEC computes in floating point with a tolerance of about 1e-8 per angle; the audit AUD5 got "equivalent" for one extra `rz(1e-8)` (true distance 5e-9) and for 24000 nearly cancelling rotations (true distance 3.6e-8). In development versions (never released) this label was called `proved-qcec` |
| `checked-numeric` | QCEC gave no answer or more than 12 used qubits: 4 random product states on the used qubits (up to 24, double precision), each must give 1 - \|<a\|b>\| <= 1e-12 (state distance about 1.4e-6; rounding gives about 1e-15 per circuit, so the margin is 1e3). A numerical check, **not** a proof: an error below about 1e-6 (an extra `rz(1e-6)` has infidelity 2.5e-13) is not seen |
| `unverified` | nothing could be checked, **or QCEC said "not equivalent" while the numerical check passed** (the two checks disagree; seen on random circuits with 4000 gates): **no result is returned** (exit code 3), unless `--allow-unverified` (then the Qiskit result, exit 2) |

A candidate that fails the check is dropped (`HwResult.refuted`). **Only `proved-within-eps` is a proof** (a rigorous bound of 1e-9, not exact equality); `checked-qcec` and `checked-numeric` are not. `--require-proof` accepts `proved-*` only and ends with exit code 3 when the rot prover has no answer for the circuit; `--no-rot-proof` (`rigorous=False`) skips the proof attempt. If you accept the tolerance of QCEC (about 1e-8 in operator norm, see the table), use the separate flag `--require-qcec` (`require_qcec=True`): it accepts `checked-qcec` and nothing weaker.

**"Better" is a statement about a model, not about the real chip.** The fidelity is the product of gate, readout and idle (T1/T2)
terms from one calibration snapshot of a fake backend (`qoptct.hw.metrics`); the real-chip check above measured only 0-5 % gain, and the
estimate is optimistic. qoptct maximises exactly this number (it is the objective of the portfolio), so the fidelity column is the
metric that qoptct optimises itself; the number of two-qubit gates, the two-qubit depth and the duration are by-products and are
reported separately. Nothing was run on IBM.

**What was measured, and what is not repeated here.** The accepted measurement is the scouting run on three fake chips against the best of
10 Qiskit O3 seeds and TKET (table "Measured results" above, `results/measurements/HW1/tables.md`). A later run (HW2) gave the competitors
the same final region polish that qoptct uses (the circuit is moved to the best-calibrated isomorphic region of the chip); the fidelity advantage
became clearly smaller, because part of the earlier advantage was the region choice. The per-chip tables of that run were not independently
recounted, so their numbers are not quoted in this README. qoptct loses or ties on some circuits (for example `randomcircuit_10`,
`vqe_two_local_6`, `qwalk_5`). Compare with your own circuits and chip before relying on the model.

Results on 76 algorithmic circuits (4-30 qubits), methods, the comparison with Qiskit level 3 and tket, the noisy
simulation and the limitations are in [`docs/HW.md`](docs/HW.md). Those gains are model figures (fake backends); on a
real chip the measured gain in fidelity was 0-5 % on small circuits:

### Check on a real chip (ibm_kingston, 20.11.2026, one job per experiment)

Two experiments, one Sampler job each, success criteria written down before submission
(`docs/real_runs/2026-11-20_ibm_kingston/`). Statistical error: about 0.01 (2000 shots) and 0.025 (400 shots).

* **`qoptct hw` against Qiskit O3 (best of 5 seeds), 4 small circuits.** qoptct is better by +5 % (QFT-5) and +4 %
  (adder) in Hellinger fidelity, with fewer two-qubit gates (25 against 30; 27 against 43); on QAOA-5 and the Heisenberg
  chain the difference is within noise. Mean ratio 1.02. By the pre-set criterion (success needed at least 3 of 4
  circuits and a mean ratio of at least 1.05) the result is a **draw**, not a success.
* **Measurement-based erasure on the chip loses to ordinary uncomputation on every block checked** (adder2, adder3,
  cmp2); the hybrid lost as well (lookadd2x2, X test: 0.682 against 0.772). The model badly underestimates the cost of a
  measurement in the middle of a circuit (adder2: predicted 0.918, measured 0.525). The hybrid won only in the model.
  Therefore dynamic variants are no longer chosen by the model: only by the explicit option `--allow-dynamic`
  (`allow_dynamic=True`), which prints a warning.
* **The calibration estimate stays optimistic** (adder after `qoptct hw`: estimate 0.877, measured 0.781). Use it to rank
  variants, not as an absolute number.

## Measurement-based erasure on hardware: `qoptct dyn` (new in 0.6, experimental)

On IBM chips the default is the ordinary (static) uncomputation of a logical AND (reverse gadget, 3 CX); measurement-based
erasure with a classical correction (M) and the hybrid (H: single ANDs reversed, multi-term erasures measured) are **not
selected automatically**: `DynErasePass`, `choose_circuit` and `qoptct dyn choose` always return the static form unless
`--allow-dynamic` (`allow_dynamic=True`) is given, which prints a warning. `qoptct.dyn` compiles the variants of an
arithmetic block for a backend calibration and lists their model estimates. Reason: on a real chip (ibm_kingston,
20.11.2026) the model strongly underestimated the cost of a measurement in the middle of a circuit (adder2: predicted
0.918, measured 0.525), and the hybrid lost to ordinary uncomputation (0.682 against 0.772); it won only in the model
(a measurement with feed-forward idles every live qubit for about 2.8 µs). `qoptct dyn choose adder 4 --backend
FakeBoston`; with `--route SEC` the static variant is compiled by `qoptct.hw`. Extra: `pip install "qoptct[dyn]"`.
Model figures come from chip models and calibration snapshots; the real-chip check is described under `qoptct hw`.


## Cost models — read this before comparing numbers

The same benchmark has different "best" numbers in different models. All tables say which model they use.

| model | allowed in the output | input wires | ancillas | checked by |
|---|---|---|---|---|
| **unitary** | Clifford+T gates only, same wires | arbitrary state | none | full unitary / PyZX / numerical |
| **strict** (measurement-based) | + fresh ancillas in \|0>, mid-circuit measurements, classically controlled Clifford gates | **all** `.qc` wires are data in an arbitrary state, including wires the benchmark intends as ancillas | fresh ones must end in a basis state, unentangled | `verify_qasm` (strict), `verify_big` |
| **clean** (clean ancillas) | as strict | wires listed in the `.i` line are data; **the other `.qc` wires start in \|0> and must end in \|0>** (the intended use of e.g. `tof_n`, `mod_red_21`) | as strict | `verify_qasm(clean=True)` |

* *unitary* is the model of most circuit-optimization papers (Nam et al., PyZX, GUOQ, Quarl, …).
* *strict* is stronger than *clean*: a strict circuit is valid in the clean model, not vice versa.
* In both measurement-based models the logical AND costs 4 T and its uncomputation 0 T (Gidney 2018); that is
  why T counts there are far below unitary ones. They must not be compared with unitary T-count records.
* Published H-gadget T-count records (TODD/FastTODD, AlphaTensor-Quantum) use yet another model (gadget ancillas,
  no classical feed-forward on the output). They are listed for orientation only.

## Results (23 benchmarks)

| circuit | qubits | Toffolis | input T/CX | unitary T/CX | strict T/CX (+extra) | clean T/CX (+extra) |
|---|---|---|---|---|---|---|
| adder_8 | 24 | 57 | 399/409 | 193/223 | — | — |
| barenco_tof_10 | 19 | 32 | 224/192 | 72/72 | 59/48 (+3) | 59/48 (+3) |
| barenco_tof_3 | 5 | 4 | 28/24 | 16/14 | 8/9 (+2) | 8/9 (+2) |
| barenco_tof_4 | 7 | 8 | 56/48 | 24/24 | 12/13 (+3) | 12/13 (+3) |
| barenco_tof_5 | 9 | 12 | 84/72 | 32/32 | 16/17 (+4) | 16/17 (+4) |
| csla_mux_3 | 15 | 10 | 70/80 | 64/64 | 40/70 (+1) | 28/84 (+3) |
| csum_mux_9 | 30 | 28 | 196/168 | 84/112 | — | — |
| gf2^4_mult | 12 | 16 | 112/99 | 68/86 | 58/115 (+0) | 36/79 (+1) |
| gf2^5_mult | 15 | 25 | 175/154 | 115/132 | 90/183 (+0) | 56/124 (+1) |
| grover_5 | 9 | 48 | 336/288 | 166/160 | 124/155 (+4) | 124/155 (+4) |
| ham15-low | 17 | 23 | 161/236 | 97/179 | — | 68/177 (+1) |
| mod5_4 | 5 | 4 | 28/28 | 7/10 | 4/11 (+1) | 4/11 (+0) |
| mod_mult_55 | 9 | 7 | 49/48 | 35/39 | 20/35 (+2) | 12/24 (+1) |
| mod_red_21 | 11 | 17 | 119/105 | 73/61 | 44/58 (+5) | 28/48 (+0) |
| qcla_com_7 | 24 | 29 | 203/186 | 95/111 | 59/565 (+37) | 59/565 (+37) |
| qcla_mod_7 | 26 | 59 | 413/382 | 237/256 | — | — |
| qft_4 | 5 | 2 | 69/46 | 67/37 | 53/265 (+42) | 53/265 (+42) |
| rc_adder_6 | 14 | 11 | 77/93 | 47/65 | 24/54 (+6) | 24/53 (+6) |
| tof_10 | 19 | 17 | 119/102 | 71/54 | 59/71 (+3) | 36/37 (+1) |
| tof_3 | 5 | 3 | 21/18 | 15/12 | 8/10 (+2) | 8/9 (+1) |
| tof_4 | 7 | 5 | 35/30 | 23/18 | 12/15 (+3) | 12/13 (+1) |
| tof_5 | 9 | 7 | 49/42 | 31/24 | 16/20 (+4) | 16/17 (+1) |
| vbe_adder_3 | 10 | 10 | 70/70 | 24/28 | 12/33 (+3) | 12/33 (+3) |

Best point per model: unitary = minimum CX; strict and clean = minimum T (then CX, then extra qubits). Other Pareto points (e.g. fewer extra qubits) are in results/TABLE.md.

Totals over the circuits that have a result in the model: unitary: 23 circuits, T 3093→1656, CX 2920→1813; strict: 19 circuits, T 1924→718, CX 1725→1747; clean: 20 circuits, T 2085→671, CX 1961→1781

Full tables with Pareto fronts and provenance: `results/TABLE.md`, machine-readable `results/table.csv`;
circuits: `results/best/<model>/<name>.qasm` and `results/pareto/<model>/`.

## Cryptographic building blocks (new in 0.5)

`results/crypto/` holds circuits of building blocks of quantum attacks on AES and elliptic-curve cryptography, each
with its reference (`.qc`) and a `.json` record (counts, model, wire layout, verdict). **Every circuit there is
proved by `qoptct kprove`** for all inputs and all measurement outcomes; only PROVED circuits are included.
References of the AES and GF(2^m) circuits were checked against independent definitions (AES tables and the
MixColumns test vector of FIPS-197; GF(2^m) arithmetic); linear references were generated from the definition,
independently of the circuit. Model: logical AND = 4 T + 3 CX, uncomputation by X measurement = 0 T (Gidney 2018);
"CX" below counts `cx` and `cz`, including classically controlled ones.

| circuit | what | AND (T) | CX | qubits | compared with |
|---|---|---|---|---|---|
| `aes_sbox_clean_330cx` | \|x,0⟩ → \|x,S(x)⟩ | 32 (128) | 330 | 26 | same AND count as Meuli et al. 2019 (arXiv:1908.01609: 32 AND at 48 qubits); the difference here is 26 qubits and the CX count. T-depth 98 — designs optimized for depth use 34 AND at T-depth 4–6 |
| `aes_sbox_depth4_33and` | \|x,0⟩ → \|x,S(x)⟩, AND-depth 4 | 33 (132) | 552 | 44 | published AND-depth-4 designs: 34 AND |
| `aes_sbox_strict_371cx` | y ⊕= S(x), any y | 32 (128) | 371 | 26 | |
| `aes_isbox_clean_339cx`, `aes_isbox_strict_365cx` | S⁻¹, clean / any y | 32 (128) | 339 / 365 | 26 | |
| `aes_sbox_inplace_64and`, `aes_isbox_inplace_64and` | \|x,0⟩ → \|0,S(x)⟩ (and S⁻¹) | 64 (256) | 704 / 710 | 26 | Toffoli-model in-place results are not directly comparable |
| `aes_mixcolumns_90cx` | one MixColumns column in place | 0 | 90 | 32 | published in-place CNOT circuits: 92 (Xiang et al. 2020), 91. Depth 34 is worse than theirs (28–30), and the output bits end on permuted wires (`out_wires` in the .json); circuits that may use new wires (g-XOR metric) reach fewer XORs |
| `lookup_c6_w32_40and`, `lookup_c6_w21_33and` | table lookup z ⊕= T[a], 6-bit address, 32 / 21-bit word | 40 / 33 | 1477 / 991 | 47 / 40 | 2^c − c − 1 = 57 AND for the standard lookup. The idea of a narrow lookup combined with an adder in the Gidney–Ekerå framework is due to Luongo et al. 2025 (arXiv:2502.17325); with lookups shared between several primes (Sharma–Lau 2026) this construction gives no gain |
| `gf2m_mult_m8_clean` | c = a·b in GF(2^8) | 26 (104) | 347 | 25 | small analogue of the m = 163…571 multipliers |
| `gf2m_mult_m163_908and` | c ⊕= a·b in GF(2^163) (NIST polynomial), any c | 908 (3632) | 75 823 | 490 | same model as Kim et al. 2022 (992 Toffoli) and Garn–Kan (999); smaller bilinear complexity published (906, arXiv:1303.7082). Proved by the `exact2` engine (degree ≤ 2) |
| `gf2m_square_m{163,233,283,409,571}_*` | in place a ← a² mod f (NIST polynomials) | 0 | 875 / 825 / 1534 / 1418 / 3239 | m | compared with the generic in-place bound m² − m used in the literature, not with a published circuit. The earlier lab files are kept as proved; the generator `gf2m_square(m)` builds 798 / 825 / 1386 / 1418 / 3239 CX, and the circuits for m = 163 (`..._798cx`) and m = 283 (`..._1386cx`) are in the registry as well |

What is **not** claimed: no record for whole attacks (RSA, ECDLP); this release contains proved building blocks, not
end-to-end attack circuits. The measurement-based erasure of GF(2^m) products (used for division circuits) was
published before by Khattar et al. 2025 (arXiv:2510.10967).

### Generators: `qoptct.crypto` (new in 0.5)

Pure functions (same arguments, same circuit) that build the arithmetic of these attacks in the logical-AND model,
with OpenQASM 3 output, a bit-sliced checker and, for small sizes, an exact proof in the tests. Counts are logical
ANDs (= Toffoli, 4 T each).

| function | what | count | compared with |
|---|---|---|---|
| `kaliski_inverse(p, n=None, reduction='generic'\|'special', clean=False, legacy=False)` | Kaliski modular inversion, result −x⁻¹·2^{2n} mod p | 12n²−8n−3 AND forward (generic; `legacy=True`: 12n²+n), 11n−2 qubits (generic); P-256 special 664 966 AND / 5 513 qubits, secp256k1 657 503 / 3 107 | Litinski 2023 (arXiv:2306.08585): 26n²+2n in the same model. The count was checked by counting for every n tried up to n = 256; it is not proved for all n. Proved exactly at n = 256 by `qoptct compose` (segments and lemmas by machine, the gluing by a written argument, `qoptct/verify/compose/PROOF.md`) |
| `multiply(n, karatsuba_levels=0, legacy=False)`, `square(n, ...)` | integer x·y and x² (no reduction) on conditionally inverted additions | base n²+4n−2 and (n²+7n−16)/2; n = 256, 3 Karatsuba levels: 37 826 / 22 145 (published construction `legacy=True`: 37 880 / 22 332) | squaring with 3 Karatsuba levels is −33.2 % ANDs against the base formula of Häner et al. (arXiv:2609.05625, Sec. VII.A: ½n(n+3)−1 = 33 151), at the cost of qubits (3 000 vs 1 275 at L = 0) and garbage (clearing it by the inverse pass: 44 277 ANDs in total). Häner et al. also give a one-level Karatsuba squaring (App. A, Algorithm 7) without a published count; our one level (L = 1, 27 049) is −18.4 % against 33 151. The conditionally inverted additions and the one-level Karatsuba squaring on them are their ideas; the multi-level recursion with garbage is ours. The base multiplier is not better than theirs |
| `fold.reduce_special(p, method='auto')` | reduction of a 2n-bit product modulo p = 2^n − c, NIST P-256 (Solinas), Mersenne P-521 | 2^255−19: 1 304, secp256k1: 2 175, P-256: 2 744 | not a record: special-prime arithmetic is already in arXiv:2606.02235 and 2609.05625. The fair comparison is the whole modular multiplication, ≈ −11 % only for special primes |
| `lookup.narrow_lookup(table, c, w)`, `lookup.lookup_add`, `lookup.qroam1_lookup` | table lookup z ⊕= T[a] with a bilinear address split; QROAM s = 1; measurement-based unlookup | 6→32: 40 AND (2^c−c−1 = 57) | the narrow lookup inside lookup-add in the Gidney–Ekerå framework is due to Luongo et al. 2025 (arXiv:2502.17325); QROAM is Berry et al. 2019 / Low et al. 2018. The saving is per lookup, not end-to-end |
| `gf2m_multiply(m)`, `gf2m_square`, `gf2m_inverse`, `gf2m_divide` | GF(2^m) for the NIST binary fields: CRT bilinear multiplier, in-place squaring (CNOT only), Itoh–Tsujii inversion / division | m = 163…571: 908 / 1 343 / 1 669 / 2 501 / 3 569 AND per product | same model as Kim et al. 2022 and Garn–Kan; smaller bilinear complexities are published (arXiv:1303.7082: 906 / 1 340 / 1 668 / 2 495 / 3 566). Measurement-based erasure of product registers: Khattar et al. 2025 (arXiv:2510.10967) |

```python
from qoptct.crypto import kaliski_inverse, multiply, square, gf2m_mult_count, default_modulus
from qoptct.crypto import fold, lookup
import random

kaliski_inverse(13).counts()['AND']                    # 157 = 12·4² − 8·4 − 3 (legacy=True: 196)
multiply(256, karatsuba_levels=3).counts()['AND']      # 37826 (+ garbage, uncomputed after use; legacy=True: 37880)
fold.reduce_special(fold.P25519).n_and                 # 1304
table = [random.getrandbits(32) for _ in range(64)]
lookup.narrow_lookup(table, 6, 32).n_and               # 40 for most random tables (sometimes 41)
gf2m_mult_count(163, default_modulus(163))['AND']      # 908
c = square(8); qasm, ref = c.to_qasm(), c.reference_qc()   # circuit and independent reference for `qoptct kprove`
```

### Physical cost: `qoptct estimate` (new in 0.5)

`qoptct.estimate` turns logical counts (Toffoli/AND, logical qubits, optionally reaction depth) into physical
qubits, runtime and failure probability of a surface-code run. These are **formula models calibrated on the papers**
— `ge2019` (Gidney–Ekerå 2019, arXiv:1905.09749), `gidney2025` (Gidney 2025, arXiv:2505.15917), `litinski2023`
(Litinski 2023, arXiv:2306.08585, active volume and baseline) — **not a layout tool or a compiler**. Each model
assumes the structure of its paper (e.g. `gidney2025`: few hot qubits, the rest in cold storage), so results are
comparable only within one model. `qoptct estimate --check` reproduces the published figures (within 0–4 % for the
exact GE layout, Gidney 2025 and Litinski; the generic GE model differs more, see the module docstring).

```
qoptct estimate --toffoli 6.5e9 --qubits 1399 --shots 9.2 --model gidney2025   # ≈ 0.89 M physical qubits, ≈ 5 days
qoptct estimate --check
```
```python
from qoptct.estimate import estimate
r = estimate("litinski2023", toffoli=1.09e8, qubits=3000)
r.physical_qubits, r.runtime_s, r.failure_prob, r.code_distance
```

### Exact point addition, residues, modular adders, binary curves (new in 0.6)

Building blocks added to `qoptct.crypto`; used as modules (`from qoptct.crypto import ecpoint, residue, modadd, gf2ec`).
All counts are logical ANDs (= Toffoli) in the same model as above.

* `ecpoint.ec_point_add(p, a, b, Q)`, `ec_point_add_window(...)`: **exact** complete addition of a classical point Q to a
  quantum point P on a prime-field curve (also for P = O, P = Q, P = -Q, P = -2Q); the windowed form takes Q from a table.
  P-256 / secp256k1, n = 256: 3 031 380 / 3 023 913 ANDs (6 724 / 6 916 qubits) in the default construction on the library
  blocks (Kaliski core, `mulsq`, `fold`); `legacy=True` keeps the lab construction (3 041 421 / 3 033 954 ANDs,
  6 742 / 6 934 qubits). This is an exact scheme, not the cheapest known one: the approximate schemes of 2026
  (arXiv:2609.05625, arXiv:2606.02235) are cheaper and use fewer qubits (they have a non-zero failure probability).
  Checked exhaustively on small curves, on edge points at n = 256, phases by sparse simulation.
  **The full exact point addition is proved at n = 256** (P-256 and secp256k1; classical Q and the window w = 4) by
  `qoptct compose ecverify` (about 2 minutes and 1.5-2.1 GB per run). What exactly is proved:
  * PROVED is valid for the default full check: the chain of segment proofs plus the final strict run of the circuit on
    concrete points. A run without that final run (`--no-test`, `test_samples=0`) is never reported as PROVED (status
    UNKNOWN, field `chain_status`): an independent audit showed that the chain alone could be fooled (see CHANGELOG, Fixed).
  * By machine: the circuit repeats the word-level program (every segment of the OpenQASM text: ROBDD segments, algebra
    sub-goals for the products and reductions, syntactic mirror segments for the uncompute halves; the Kaliski lemmas by Z3).
    That the word-level program equals P + Q is a written theorem (`PROOF.md`, part II) checked by enumeration over all
    curves with p <= 31 and by runs at n = 256, not a machine proof.
  * Domain: points of the curve and O; p prime; odd group order; order of Q above 4; Karatsuba L = 3; window w = 4
    (every index k). `legacy=True` is not proved.
  * Trusted in addition: the code of the provers (walker, ROBDD, algebra prover, Z3), not checked by an independent tool.
* `residue.fold_accumulator(q, clen, nbits)`: compression of the accumulator modulo q (loop 2 of Gidney 2025):
  106 / 138 / 148 ANDs for q = 1 574 500 against 682 by the formula of the paper. Against the exact count of the
  paper's circuit (352-418) the gain is smaller; the junction with the next step (loop 3) was argued in words and not
  checked on a whole circuit. Proved by `qoptct kprove` for 29 bits / window 4 and 32 bits / window 4 at l = 21.
* `lookup.davio_lookup(..., fanout='gray')`: optional Gray-code fan-out of CX; up to -68 % CX on large tables
  (c = 10, w = 1024: 167 231 instead of 528 201 CX, same ANDs). It is an option, the default is unchanged.
* `modadd`: modular adders / subtractors, doubling, comparisons. Modular addition 4n-2 ANDs (published: 4n), a gain of 2 ANDs.
* `gf2ec.gf2_point_add(m, ...)`: point addition on a binary curve over GF(2^m), second point classical:
  m = 163: 18 160 ANDs (10 registers) / 29 056 (4 registers); m = 409: 55 006. Exceptional cases (point at infinity,
  P1 = P2, P1 = -P2, P1 + P2 = +-P2) are **not** handled, as in Banegas et al. 2021 and Taguchi-Takayasu 2023.
  With the default `lowering='crt'` the 4-register variant for m = 163 needs 1 142 qubits; 981 qubits need
  `lowering='parity'` (about 6 times more CX).

### Models of whole attacks: `qoptct estimate --attack` (new in 0.6)

`qoptct.estimate.logical` reproduces the logical cost (ANDs, logical qubits) of published RSA, ECDLP and AES-Grover
algorithms and gives the same frameworks with the blocks of `qoptct.crypto`. It is a resource-estimation tool: **the
numbers are models built from checked blocks, not end-to-end circuits.** Every line has a status: `published`
(reproduces the number of the paper), `qoptct` (blocks checked, whole circuit not built), `estimate`.

```
qoptct estimate --list-attacks
qoptct estimate --attack ecdlp-p256 --variant L0
qoptct estimate --attack rsa2048-g25
qoptct estimate --check-attacks        # compares with the published tables
```

For ECDLP on P-256 and secp256k1 (Litinski 2023 framework) the point addition in the model is the real exact scheme
of `ecpoint.ec_point_add`, proved at n = 256 (see above): P-256 / secp256k1, L3: 3 031 380 / 3 023 913 ANDs at
6 724 / 6 916 logical qubits; L0: 3 284 271 / 3 276 804 ANDs at 4 365 / 4 557 qubits (the count of the circuit is
compared with the constants in a test). With the 13 windows of 16 bits of the framework the total is 40 269 892 / 40 172 821
Toffoli (L3) and 43 557 475 / 43 460 404 (L0); physical estimate (Litinski model, reaction-limited): P-256, L3 about
13.0 million physical qubits and 0.121 megaqubit-days, L0 8.45 million and 0.085, against 0.175 for the published
scheme. Only the point addition is a proved circuit; the rest of the ECDLP circuit (windows, lookups) is a model. This is
an exact scheme: the approximate schemes of 2026 are cheaper and use fewer qubits.

## Proofs about Qualtran blocks: `qoptct qualtran` (new in 0.7)

Optional (`pip install "qoptct[qualtran]"`: Qualtran 0.7.0 and z3-solver).  qoptct lowers Qualtran blocks gate by gate with a
strict bridge and proves them with its own unchanged provers.  Proved for the stated sizes and assumptions: the Kaliski modular
inversion (n up to 256, three 256-bit primes), the Montgomery multiplier (n = 256, windows 1 and 2; n = 64, window 4; patched
Qualtran), the point addition `ECAdd` and `ECWindowAddR` at n = 256 (patched Qualtran; the boxes of the multiplier and the inverse
are taken with contracts that are themselves registry results), and the pairs "block + its `uncompute=True` twin = identity".

```
qoptct qualtran results                          # the table of the proved results (registry shipped with the package)
qoptct qualtran prove montgomery --n 16 --w 1    # exit code 0 only for PROVED
qoptct qualtran pair kaliski --n 16 --p 32749
qoptct qualtran check "qualtran.bloqs.arithmetic.addition.Add(QUInt(3))"
```

Every result states its Qualtran variant (the proofs of the multiplier and of the point addition are made for patched copies; the
installed Qualtran is never modified), its hashes, assumptions and the command that reproduces it.  The Kaliski proof at n = 256
uses canary evidence shipped with the package and accepted only for exactly this client.  Details, table and assumptions:
[`docs/QUALTRAN.md`](docs/QUALTRAN.md).

## Proofs about other libraries, rotations, the circle (new in 0.8)

qoptct 0.8 teaches its exact provers the circuits of other libraries.  Each part is a command; the exit code is 0 only for PROVED.

```
qoptct qiskit prove cdkm-half 256        # Qiskit library adders, comparators, AND / OR / XOR gates (all inputs)
qoptct projectq results                  # ProjectQ: Binary_ECC multipliers m = 8 ... 283, libs.math blocks (extra `projectq`)
qoptct dyadic prove qft.qasm --qft       # circuits with rotations pi*p/2^k: QFT, Draper adders, QFT multipliers
qoptct auto results                      # Qualtran blocks proved from their decomposition, no code per block (n = 256)
qoptct loop verify --state results/loop/state   # propose -> prove -> accumulate: journal of proved improvements
qoptct results                           # one table of everything proved, over all registries
```

* **Qiskit and ProjectQ** are proved gate by gate; rotations that are not multiples of pi/4 (the QFT, Draper adders, QFT multipliers,
  `AddConstant`) go to the new prover `qoptct.dyadic`.  A Qiskit float angle is read as pi*p/2^k when it lies within 32 ulp of such a
  value (a large angle is first reduced exactly modulo 4 pi; if it is not within the tolerance the answer is UNKNOWN).  ProjectQ stores
  its angles rounded to 12 decimals, so a close non-dyadic angle can coincide with a dyadic one after the rounding; what is proved is
  the circuit with the exact dyadic angles from which the stored numbers come.  Registers of a reference circuit are matched by name,
  and a gate is taken by its name only when it is a standard Qiskit gate class (a user gate is unrolled by its definition).
* **`qoptct.dyadic`** is a path-sum prover with phases modulo 2^K.  Qiskit QFT and the Draper adder are proved up to n = 256, the QFT
  multiplier up to n = 32, ProjectQ's QFT up to 39 qubits.  Adders and multipliers in the Fourier basis rest on a stated lemma (a
  geometric sum), listed in the answer.
* **`qoptct auto`** descends into the decomposition of a Qualtran block and proves it by composing the contracts of its parts; 14
  results at n = 256 (the 0.7 results are repeated with equal program hashes).
* **`qoptct loop`** lets proposers suggest circuits, proves them, and keeps a hash-chained journal; the shipped journal has 116 proved
  records and re-checks with `qoptct loop verify`.

Every PROVED at the largest size comes with at least 20 canaries (damaged variants that must not be proved), with two exceptions that the
registries and `qoptct results` state: Qiskit `comparator-gate` (n = 16, no canaries: one proof of its 415 073 gates takes 46 minutes) and
Qiskit `modular-adder-gate` (canaries at n = 32; some mutants at n = 256 exceed the memory limit of the prover).  Overview, assumptions and
reproduction commands: [`docs/FOREIGN.md`](docs/FOREIGN.md); details in `docs/QISKIT.md`, `PROJECTQ.md`, `DYADIC.md`, `AUTO.md`, `LOOP.md`.

### `rot optimize` and `QoptRotPass`

```
qoptct rot optimize IN.qasm -o OUT.qasm [--report r.json] [--no-cx]
```
Every output is proved against the input (`rot fold` prover); if not, the input is written and the exit code is 2.
In Qiskit: `QoptRotPass(max_eps="1e-12", require_proof=True)`.  After `run`, `last["verification"]` is `proved-exact`
(total bound 0) or `proved-within-eps` and `last["epsilon"]` is the rigorous total bound (operator norm, up to a global phase,
summed over the replaced runs); a run whose bound would push the total above `max_eps`, or that has no strict bound, is not replaced.

### Depth: `--objective` (rot optimize, rot optimize --blocks, rot pauli)

```
qoptct rot optimize in.qasm -o out.qasm --objective cx|depth|balanced
```

- `cx` (default): fewest CX, exactly as before. The written layout is the shallowest of several exactly equivalent ones
  (tree-shaped parity ladders; gates exchanged only when they commute, e.g. CX with a common control). CX never changes.
- `depth`: the candidate with the smallest depth wins; CX never above the input's. For `--blocks` a re-synthesised
  2-qubit block is kept only if its depth does not grow.
- `balanced`: a candidate / block is accepted when the CX it saves is at least the depth it adds.
Every output is proved by the same prover as before. For `--blocks` the exchange of commuting gates is made after the
certificate and checked independently (`qoptct.rot.depth.check_permutation`); if that check fails the unscheduled text is kept.

### `rot pauli`: Pauli-rotation resynthesis

```
qoptct rot pauli IN.qasm -o OUT.qasm [--report r.json] [--pauli-budget 120]
```
The circuit is written exactly as a Clifford times Pauli rotations (`qoptct.rot.pauliframe`); windows of k rotations are
re-synthesised as a Pauli network (Rustiq, `qiskit.synthesis.synth_pauli_network_rustiq`, order kept up to commutation; its
angles are placeholders replaced by the exact angles) followed by a Clifford fix-up (Qiskit Clifford synthesis).  A window is
replaced only if it has fewer CX.  The written output is PROVED against the input by the exact Pauli-frame normal form only
(same Clifford, same rotations in the same commutation order, equal exact angles; up to a global phase), with the same
standard-reader checks as `rot optimize`.  It is used only if it has strictly fewer CX than the `rot optimize` result;
otherwise that result is written (report `stage`: pauli | optimize-full | optimize-fold-only | none).  The number of rotations
does not change (on VQE / QAOA / QNN no two rotations merge); the gain is in CX, the depth often grows.

### PROVED-WITHIN-EPS: `rot check` and `rot synth`

```
qoptct rot check IN.qasm OUT.qasm --eps 1e-14     # float output of another compiler (e.g. Qiskit O3) against its input
qoptct rot synth IN.qasm -o OUT.qasm --eps 1e-6  # every arbitrary rotation -> Clifford+T, total error <= eps
```

`PROVED-WITHIN-EPS eps` means: an **exact twin** of the circuit in the file (the same gates; every float angle replaced by an
exact form such as `theta + pi/2`, every Clifford+T word replaced by the exact rotation it approximates) is PROVED equal to the
reference by the exact provers above, **and** a rigorous upper bound of the distance between the circuit and its twin is at most
eps.  The distance is the operator norm minimised over one global phase (the diamond distance is at most twice that).  The bound is
a sum over gates (triangle inequality): for a float angle 2|sin(d/4)| <= |d|/2, for a word the exact value sqrt(2 - |tr(P^dag W)|)
of the word's matrix, which is computed exactly in Z[1/sqrt2, i] with integers.  All bound arithmetic is rational: pi, sqrt 2,
cos and sin are enclosed in intervals with outward rounding; no floating point.  A float literal means the IEEE double it
denotes; the reference is read in the usual way (floats within 32 ulp of pi*p/2^k as that angle) and the cost of that reading is
added to the bound.  FIX5 (audit AUD5 H1): the exact discrepancy between OUR exact reading and the Qiskit (float) reading of each file (`reader_discrepancy` in the report, from `qoptct.stdgate`, a strict upper bound of the operator norm) is added too, for the reference and for the output. `PROVED (exact)` is therefore given only when this discrepancy is exactly 0 (e.g. circuits made of h, x, cx, s, t ...; a float such as `rz(pi/4)` is never exactly pi/4 for Qiskit, so it gives `PROVED-WITHIN-EPS` with a bound of about 1e-16); if the bound including it exceeds eps the answer is NOT PROVED. If the Qiskit reading has a different gate structure and only the matrix comparison (tolerance 1e-9) could confirm it, there is no rigorous bound and the answer is NOT PROVED. The standard-reader check applies to both files as for PROVED.

For `rot check` there is a second way to the same status: the Pauli-frame normal form (`qoptct.rot.pauliframe`; every circuit
is written exactly as a Clifford times a product of Pauli rotations) proves that both circuits have the same Clifford and the
same Pauli rotations in the same order, and the differences of the rotation angles are bounded rigorously and added to the bound.
This handles foreign outputs whose H / CX skeleton was rewritten (Qiskit O3 on amplitude estimation).  `rot synth` uses only
exact twins. 

What it does **not** mean: not "exactly equal" (that is PROVED; a bound of 0 gives PROVED); not a statement about the global
phase; not about noise or hardware.  The floats that choose the twin (`rot check`: each float of OUT is matched to the nearest
`k pi/4`, `+-a + k pi/4` or `+-a +-b + k pi/4` with angles a, b of IN within 64 ulp) and the words from gridsynth are not trusted:
a wrong choice gives NOT PROVED, never a wrong status.  `rot synth` splits eps equally over the N rotations it synthesises
(Ross-Selinger gridsynth from Qiskit), checks every word against the exact angle, writes the certificate (segment -> angle) to the
report and checks the written file independently; if anything fails, the input is written back (exit code 2).
Circuits with parameters are refused by `rot synth` (bind them first).

## Hardware check (IBM Quantum)

On `ibm_marrakesh`, the unitary `qopt` circuits returned the correct answer more often than the input circuits on all
five benchmarks tried (+2 to +10 percentage points), while the measurement-based circuits were worse on current
hardware (mid-circuit measurement latency). Details: `results/hardware/README.md`.

## Comparison with nine tools (summary; details in `results/COMPARISON.md`)

Tools run on the same files: Qiskit 2.6.1, PyZX 0.10.8, pytket 2.18.5, Cirq 1.7, Q# Resource Estimator 1.31,
Qualtran 0.7.0, pyLIQTR 1.0.1, Qrisp 0.9.10, PennyLane 0.45.1. All produced circuits were verified with the same
checker; estimates without circuits are marked as such.

| circuit | best tool circuit by T (as-is or MCX rewrite) | best tool circuit by CX | qopt unitary | qopt strict | qopt clean |
|---|---|---|---|---|---|
| barenco_tof_3 | 8/9 +2 (PennyLane 0.45.1, and_ladder; strict) | 8/9 +2 (PennyLane 0.45.1, and_ladder; strict) | 16/14 | 8/9 (+2) | 8/9 (+2) |
| barenco_tof_4 | 12/13 +3 (PennyLane 0.45.1, and_ladder; strict) | 12/13 +3 (PennyLane 0.45.1, and_ladder; strict) | 24/24 | 12/13 (+3) | 12/13 (+3) |
| barenco_tof_5 | 16/17 +4 (PennyLane 0.45.1, and_ladder; strict) | 16/17 +4 (PennyLane 0.45.1, and_ladder; strict) | 32/32 | 16/17 (+4) | 16/17 (+4) |
| csla_mux_3 | 62/161 +0 (PyZX 0.10.8, full_reduce; strict) | 64/72 +0 (Qiskit 2.6.1, as-is; strict) | 64/64 | 40/70 (+1) | 28/84 (+3) |
| gf2^4_mult | 68/274 +0 (PyZX 0.10.8, full_reduce; strict) | 96/99 +0 (Qiskit 2.6.1, as-is; strict) | 68/86 | 58/115 (+0) | 36/79 (+1) |
| gf2^5_mult | 115/509 +0 (pytket 2.18.5, zxperm_fpo; strict) | 155/154 +0 (Qiskit 2.6.1, as-is; strict) | 115/132 | 90/183 (+0) | 56/124 (+1) |
| grover_5 | 166/301 +0 (PyZX 0.10.8, full_reduce; strict) | 296/288 +0 (Qiskit 2.6.1, as-is; strict) | 166/160 | 124/155 (+4) | 124/155 (+4) |
| ham15-low | 97/322 +0 (PyZX 0.10.8, full_reduce; strict) | 147/236 +0 (Qiskit 2.6.1, as-is; strict) | 97/179 | — | 68/177 (+1) |
| mod5_4 | 8/20 +0 (PyZX 0.10.8, full_reduce; strict) | 8/20 +0 (PyZX 0.10.8, full_reduce; strict) | 7/10 | 4/11 (+1) | 4/11 (+0) |
| mod_mult_55 | 35/89 +0 (PyZX 0.10.8, full_reduce; strict) | 45/48 +0 (Qiskit 2.6.1, as-is; strict) | 35/39 | 20/35 (+2) | 12/24 (+1) |
| mod_red_21 | 73/149 +0 (PyZX 0.10.8, full_reduce; strict) | 107/105 +0 (Qiskit 2.6.1, as-is; strict) | 73/61 | 44/58 (+5) | 28/48 (+0) |
| qft_4 | 67/55 +0 (PyZX 0.10.8, full_reduce; strict) | 409/45 +0 (Qiskit 2.6.1, as-is; strict) | 67/37 | 53/265 (+42) | 53/265 (+42) |
| rc_adder_6 | 47/103 +0 (PyZX 0.10.8, full_reduce; strict) | 67/83 +0 (Qiskit 2.6.1, as-is; strict) | 47/65 | 24/54 (+6) | 24/53 (+6) |
| tof_10 | 36/37 +1 (PennyLane 0.45.1, and_ladder; clean) | 36/37 +1 (PennyLane 0.45.1, and_ladder; clean) | 71/54 | 59/71 (+3) | 36/37 (+1) |
| tof_3 | 8/9 +1 (PennyLane 0.45.1, and_ladder; clean) | 8/9 +1 (PennyLane 0.45.1, and_ladder; clean) | 15/12 | 8/10 (+2) | 8/9 (+1) |
| tof_4 | 12/13 +1 (PennyLane 0.45.1, and_ladder; clean) | 12/13 +1 (PennyLane 0.45.1, and_ladder; clean) | 23/18 | 12/15 (+3) | 12/13 (+1) |
| tof_5 | 16/17 +1 (PennyLane 0.45.1, and_ladder; clean) | 16/17 +1 (PennyLane 0.45.1, and_ladder; clean) | 31/24 | 16/20 (+4) | 16/17 (+1) |
| vbe_adder_3 | 24/71 +0 (PyZX 0.10.8, full_reduce; strict) | 56/58 +0 (Qiskit 2.6.1, as-is; strict) | 24/28 | 12/33 (+3) | 12/33 (+3) |

Each tool cell: T/CX extra-qubits (tool, variant; model in which the circuit passed verification).

Honest caveats:

* **Given the gate list "as is", no tool replaces Toffolis by logical ANDs with measurement-based uncomputation
  automatically.** Unitary tools give ~7 T per Toffoli minus phase folding; Q#/Qualtran give only estimates
  (4 T per Toffoli) without a circuit.
* **When a human rewrites the circuit as a multi-controlled X** (tof_n, barenco_tof_n), tools reach our numbers or
  beat them: PennyLane's `TemporaryAND` ladder equals our clean-model tof_n points; on barenco_tof_n Qiskit's
  Khattar–Gidney syntheses with one ancilla were better than our general compiler until the MCX recognition
  (`contrib/c12`) was added. Our advantage is automatic discovery in arbitrary networks, not better gadgets.
* Third-party pitfalls and one wrong circuit of a tool are documented in `docs/FINDINGS.md`.

## How to check the results yourself

```bash
python scripts/verify_all.py --jobs 2          # re-verifies all 200 rows of results/table.csv (~40 min)
python scripts/verify_all.py --only tof_3       # one circuit
sh scripts/reproduce.sh cx out                  # re-run the optimizer on all benchmarks (see script header)
```

Every qasm in `results/` is self-contained OpenQASM 3 using `h x z s sdg t tdg cx cz`, `measure`, and `if` on
classical bits (eight files from 0.3.0 — best and Pareto points of qft_4 and qcla_com_7 — use `&&` in conditions, which
`qiskit.qasm3.loads` does not read; `qoptct prove` and `qoptct.verify` read them); data qubits are `q[0..n-1]` in the order of the `.v` line of the `.qc` file, extra qubits follow
and start in |0>.

## Limitations

What qoptct does not do, or does worse than other tools. The first group matters most when you decide whether to use it.

**Where it is not better**
* **Circuits with free rotation angles** (VQE, QAOA, QNN, most QASMBench / MQT Bench circuits): plain `rot optimize` has more CX than Qiskit O3
  and TKET on the 42 QASMBench circuits (2265 against 1399 and 1365); `rot optimize --blocks` closes the gap in CX (1340) but gives more
  rotations and more depth than O3 there. `rot pauli` gives fewer CX than O3 on 12 of 28 VQE / QAOA / QNN circuits, equal on 16, and nothing on QNN,
  `vqe_real_amp` and `vqe_su2`; the depth can grow strongly (qaoa_30: 207 to 684) and a run can take up to 313 s. The number of rotations
  and T gates is not reduced on MQT Bench by `rot pauli`. `--blocks` is not the default.
* **Depth** is not a target of qoptct (it minimizes CX and T). On 90 rotation circuits `rot optimize` raised the total depth from 7148 to 8101
  (`results/measurements/R4/summary.md`), `rot pauli` can raise it strongly, while `rot optimize --blocks` lowered it from 6825 to 5407 on its
  own set of 90 (`R6/summary.md`).
* **Toffoli networks** are the strong case, but the shipped best results (`results/`) partly come from longer development searches than one
  default run, and the hand-made clean-model constructions (`contrib/c1/best_clean`) apply only to the exact benchmark files.

**What the labels cannot give you**
* Not every result is proved. In the default `optimize` mode a result that passed only a numerical check is returned with the label
  `checked-numeric` (mostly above 10 qubits, when the exact prover and PyZX are out of time); use `--require-proof` to refuse it.
  Measurement-based results above the reach of the exact prover rely on sampled checks (the report's `final.check` / `final.proof` say which).
* Hardware mode: only `proved-within-eps` (rigorous bound 1e-9, when the rot prover can decide the circuit) is a proof; `checked-qcec` and `checked-numeric` are not, and `--require-proof` fails when no proof is found; use
  `--require-qcec` if you accept QCEC's tolerance of about 1e-8. All "better" statements in hardware mode are about a **model** of the chip
  (a calibration snapshot of a fake backend); the one real-chip experiment (4 small circuits, ibm_kingston) was a draw by its pre-set
  criterion, and the model's absolute fidelity numbers were too optimistic (see "Check on a real chip"). Nothing is ever submitted to IBM
  by qoptct itself.
* A float angle written by another tool is almost never exactly `pi * p / 2^k`, so `qoptct check` mostly answers `PROVED-WITHIN-EPS` for
  float circuits; its default `--eps` is 1e-12. On the 327 outputs of Qiskit, TKET and PyZX that we checked, 53 ended `UNKNOWN`, and the exact
  proof of an output whose structure was rewritten a lot (for example by Qiskit O3 on amplitude estimation) is slow or fails. Qiskit O3 on a
  16-qubit QFT returned a circuit at distance 2.4e-5 from its input (it seems to drop very small rotations; whether Qiskit documents this was
  not checked); `qoptct check` does not call such an output equal at eps 1e-12.
* All proofs are up to a global phase. A PROVED answer about an OpenQASM file is about the circuit that Qiskit reads from the file (see
  "What PROVED means for an OpenQASM file"); it needs `qiskit-qasm3-import` for OpenQASM 3. Expressions with functions (`sin`, `sqrt`, ...),
  division by pi and numbers above 2^20 are refused (UNKNOWN). Circuits with measurements, conditions or control flow are walls for `rot` and
  for the Qiskit rotation pass.

**Size and time**
* Runtime: the unitary default mode takes seconds for small circuits and up to an hour for the largest benchmarks; `--fast` is about five
  times shorter and gives 4.2 % more CX on the 23 Amy circuits. The measurement-based modes take minutes. Several rewriting programs have
  internal time limits, so results of the default (not `--fast`) mode can depend on machine speed; `--fast` is reproducible except when an
  emergency wall-clock cap fires (the report then says `reproducible: false`).
* Above about 100 qubits and 10^4 gates neither mode may be able to prove a result; then the input is returned.
* Above 22 qubits in total only the module results (arith, bandc, gf2m, cxpass) are available in the measurement-based modes.
* The neural models were trained on random circuits of 2 to 4 qubits; `--net` gives small gains (about 1 to 2 % CX).
* hwb6 is not included (license of the benchmark file).
* The Qiskit passes leave a user-defined gate alone even if it has a standard name (`t`, `cx`, ...), because it may not be the library gate
  (fix of a 0.8.0 bug, see CHANGELOG); such gates are therefore not optimized.

## Citation

See `CITATION.cff`. A preprint draft is in `paper/preprint.md`.

## Acknowledgements

Benchmarks from the Feynman repository (M. Amy). Logical AND construction: C. Gidney, *Halving the cost of quantum
addition*, Quantum 2, 74 (2018). Sum-over-paths verification: M. Amy, arXiv:1805.06908.
