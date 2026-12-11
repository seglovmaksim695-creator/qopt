"""``qoptct hw``: compile a circuit for a noisy IBM-like device (heavy-hex, CZ/ECR + RZ, SX, X).

    qoptct hw --backend fake_torino in.qasm -o out.qasm [--report out.json] [--measure]
    qoptct hw --list-backends

Input: OpenQASM 2 / 3 or a Feynman .qc file (unitary circuit; final measurements are removed).  The candidates
(Qiskit level 3 for every seed, qoptct logical optimization + Qiskit, the qoptct router with and without the logical
optimization) are compared by the expected fidelity computed from the calibration snapshot of the backend, the
best one is verified against the input (state-vector check on the used qubits) and written.  Fake backends only
replay stored calibration data: this command never contacts IBM Quantum and never submits a job.

Exit code 0: verified result written; 2: result written but not verified (too many used qubits); 3: input error.
"""
import argparse
from ..rot.qasm import _special_kind as _kind
import json
import sys


class AmbiguousFile(ValueError):
    """The file gives a standard gate name its own definition and the standard reader does not read it that way."""


_STD3 = ("p x y z h s sdg t tdg sx rx ry rz cx cy cz cp crx cry crz ch swap ccx cswap cu CX phase cphase id u1 u2 u3 U").split()


def redefined_standard_names(text):
    """Names that the text defines itself (`gate NAME ...` / `opaque NAME ...`) although the standard reader has a builtin gate
    of that name (Qiskit's legacy qelib1.inc for OpenQASM 2, stdgates.inc for OpenQASM 3)."""
    import re
    from qiskit import qasm2
    from ..stdgate import strip_comments
    std = {ci.name for ci in qasm2.LEGACY_CUSTOM_INSTRUCTIONS} | set(_STD3)
    return sorted(set(re.findall(r"\b(?:gate|opaque)\s+([A-Za-z_][A-Za-z0-9_]*)", strip_comments(text))) & std)


def read_qasm_confirmed(text):
    """OpenQASM 2 / 3 text -> QuantumCircuit as the standard reader (Qiskit) reads it.

    U2 (HOLES U2-H2, the T1-H1 pattern in `qoptct hw`): Qiskit's legacy reader ignores a definition that the file gives to a
    legacy name (`gate sxdg a { h a; }` is read as the library sxdg), so the compiled circuit and every label were about another
    circuit than the file.  When the file defines such a name, it is accepted only if our own reader (which follows the file)
    and the standard reader agree on the whole circuit (qoptct.rot.stdcheck); otherwise AmbiguousFile."""
    clash = redefined_standard_names(text)
    if clash:
        try:
            from ..rot.qasm import loads as rot_loads
            from ..rot.stdcheck import check_text
            chk = check_text(text, rot_loads(text, terminal_measure="keep"))
        except Exception as e:
            chk = {"agree": False, "why": "%s: %s" % (type(e).__name__, e)}
        if not chk.get("agree"):
            raise AmbiguousFile("the file defines its own gate under a standard name (%s) and the standard reader does not read "
                                "it that way, so the meaning of the file is ambiguous (%s); rename the gate"
                                % (", ".join(clash), str(chk.get("why"))[:200]))
    if "OPENQASM 3" in text[:400]:
        from qiskit import qasm3
        return qasm3.loads(text)
    from qiskit import qasm2
    return qasm2.loads(text, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)


def load_circuit(path):
    from qiskit import QuantumCircuit
    if path.endswith(".qc"):
        from .benchlib import from_qc
        return from_qc(path)
    text = open(path).read()
    c = read_qasm_confirmed(text)
    c = c.remove_final_measurements(inplace=False)
    out = QuantumCircuit(c.num_qubits, global_phase=c.global_phase)
    for ins in c.data:
        if _kind(ins.operation) == "barrier":
            continue
        out.append(ins.operation, [c.find_bit(q).index for q in ins.qubits])
    return out


def with_measurements(circ, final_map):
    from qiskit import QuantumCircuit
    out = QuantumCircuit(circ.num_qubits, len(final_map), global_phase=circ.global_phase)
    out.compose(circ, inplace=True)
    out.measure(list(final_map), list(range(len(final_map))))
    return out


def main_hw(argv=None):
    p = argparse.ArgumentParser(prog="qoptct hw", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", help="circuit: OpenQASM 2/3 (.qasm) or Feynman .qc")
    p.add_argument("--backend", default="fake_torino", help="fake_torino (Heron, CZ), fake_fez, fake_marrakesh, "
                   "fake_sherbrooke (Eagle, ECR), ...; or line:N / ring:N / grid:RxC / heavyhex:D")
    p.add_argument("-o", "--output", help="compiled circuit on the physical qubits: OpenQASM 3 (.qasm) or .qpy")
    p.add_argument("--report", help="JSON report: metrics of every candidate, qubit maps, verification")
    p.add_argument("--deep", action="store_true", help="slow mode: wall-clock budgets (5 Qiskit seeds, 20 s router search per "
                   "logical variant, 60 s logical optimization).  Default: the reproducible fast mode (about 10 s per circuit)")
    p.add_argument("--seeds", type=int, default=None, help="number of Qiskit level-3 reference runs (fast 3, --deep 5)")
    p.add_argument("--seconds", type=float, default=None, help="wall-clock search time of the router per logical variant "
                   "(overrides the work budget of the fast mode)")
    p.add_argument("--qopt-seconds", type=float, default=None, help="wall-clock time for the logical CX/T optimization (overrides the fast budget)")
    p.add_argument("--require-proof", action="store_true", help="accept only a result with a RIGOROUS proof (label proved-within-eps: "
                   "operator distance <= 1e-9 by interval arithmetic, qoptct.rot.epsilon, up to 16 used qubits; or proved-exact). Circuits the rot "
                   "prover cannot decide (for example Toffoli / T-heavy arithmetic) end with exit 3; QCEC (checked-qcec) is not a proof")
    p.add_argument("--require-qcec", action="store_true", help="accept only a result that QCEC found equivalent (label "
                   "checked-qcec, up to --formal-qubits used qubits).  QCEC computes in floating point with a tolerance of about "
                   "1e-8: it can call circuits equivalent that differ by up to ~4e-8 in operator norm.  Otherwise exit 3")
    p.add_argument("--formal-qubits", type=int, default=12, help="largest number of used qubits for the formal QCEC check (default 12)")
    p.add_argument("--allow-unverified", action="store_true", help="if no candidate can be verified, write the Qiskit result "
                   "flagged unverified (exit code 2); default: no output")
    p.add_argument("--objective", choices=["fid", "twoq", "depth", "balanced"], default="fid",
                   help="fid: expected fidelity from calibration (default); twoq: two-qubit gates; depth: two-qubit depth; "
                   "balanced: two-qubit gates + two-qubit depth")
    p.add_argument("--best", action="store_true", help="also use `rot optimize --best` (branch t1) on the logical circuit as an "
                   "alternative (ignored when this build has no qoptct.rot.best)")
    p.add_argument("--no-rot-proof", action="store_true", help="do not try the rigorous rot proof (label proved-within-eps) before QCEC / "
                   "numerical checks")
    p.add_argument("--no-rebuild", action="store_true", help="skip the rebuild of routed / native circuits by the qoptct text "
                   "optimizer (candidates named ...+blk)")
    p.add_argument("--strategies", default="qiskit,qopt+qiskit,hw,qopt+hw", help="comma-separated subset")
    p.add_argument("--no-qopt", action="store_true", help="skip the logical CX/T optimization")
    p.add_argument("--no-verify", action="store_true")
    p.add_argument("--max-verify-qubits", type=int, default=24)
    p.add_argument("--measure", action="store_true", help="append measurements of the logical qubits (bit i = qubit i)")
    p.add_argument("--list-backends", action="store_true")
    a = p.parse_args(argv)
    if a.list_backends:
        try:
            from qiskit_ibm_runtime import fake_provider as fp
            names = sorted(n for n in dir(fp) if n.startswith("Fake") and "Provider" not in n and not n.endswith("V1"))
        except ImportError:
            names = []
        print("\n".join(names + ["line:N", "ring:N", "grid:RxC", "heavyhex:D", "full:N"]))
        return 0
    if not a.input:
        p.error("input circuit required")
    try:
        qc = load_circuit(a.input)
    except Exception as e:
        print(f"error: cannot read {a.input}: {type(e).__name__}: {e}", file=sys.stderr)
        return 3
    from .formal import own_matrix_gate
    bad = own_matrix_gate(qc)        # FIX9 (AUD9-H1): the same shared check as in `qoptct optimize`
    if bad:
        why = (f"the circuit has a gate that carries its own matrix ({bad}): Qiskit computes with that matrix and its definition "
               "may differ from it, so no rigorous proof is possible")
        if a.require_proof:
            print(f"error: {why}; --require-proof cannot be met (write the gate out with standard gates)", file=sys.stderr)
            return 3
        print(f"note: {why}; only the labels checked-qcec / checked-numeric are possible", file=sys.stderr)
    from .compiler import compile_hw
    from .device import Device
    try:
        dev = Device(a.backend)
    except (ValueError, ImportError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 3
    try:
        r = compile_hw(qc, dev, seeds=tuple(range(a.seeds if a.seeds is not None else 5)) if (a.seeds is not None or a.deep) else None,
                       seconds=a.seconds if a.seconds is not None else (20.0 if a.deep else None), objective=a.objective,
                       strategies=a.strategies.split(","), verify=not a.no_verify, qopt=not a.no_qopt,
                       qopt_seconds=a.qopt_seconds if a.qopt_seconds is not None else (60.0 if a.deep else None),
                       max_verify_qubits=a.max_verify_qubits, mode="deep" if a.deep else "fast",
                       require_proof=a.require_proof, require_qcec=a.require_qcec, formal_qubits=a.formal_qubits, allow_unverified=a.allow_unverified, rebuild=not a.no_rebuild, rigorous=not a.no_rot_proof, use_best=a.best,
                       log=lambda s: print(s, file=sys.stderr))
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 3
    print(f"backend {dev.name}: {dev.n} qubits, native two-qubit gate {dev.twoq}; circuit: {qc.num_qubits} qubits, {qc.size()} gates")
    print(f"{'strategy':14s} {'2q':>6s} {'2q-depth':>8s} {'depth':>6s} {'exp.fidelity':>12s} {'duration,us':>11s}  verified")
    for nm, c in sorted(r.best.items(), key=lambda kv: -kv[1].metrics["fid"]):
        m = c.metrics
        mark = "*" if c.circuit is r.circuit else " "
        ver = (c.verification or {True: "yes", False: "FAILED", None: "-"}[c.verified]) if c.verified is not None or c.verification else "not checked"
        print(f"{mark}{nm:13s} {m['twoq']:6d} {m['depth2q']:8d} {m['depth']:6d} {m['fid']:12.4f} {m['duration_us']:11.1f}  {ver}")
    print(f"selected: {r.strategy}; verification: {r.verification}; mode: {r.mode}"
          + (" (reproducible)" if r.reproducible else ""))
    print("logical qubit i starts on physical init_map[i], is measured on final_map[i]")
    print(f"init_map  = {r.init_map}\nfinal_map = {r.final_map}")
    out = with_measurements(r.circuit, r.final_map) if a.measure else r.circuit
    if a.output:
        if a.output.endswith(".qpy"):
            from qiskit import qpy
            with open(a.output, "wb") as f:
                qpy.dump(out, f)
        else:
            # FIX9 (AUD9-H2): Qiskit's exporter rounds angles within 1e-9 of a fraction of pi; the file must be the verified circuit
            from .exactfile import ExactFileError, exact_qasm3
            try:
                text, writer = exact_qasm3(out)
            except ExactFileError as e:
                print(f"error: the result cannot be written as an OpenQASM 3 file that is exactly the verified circuit: {e}; "
                      "nothing was written (a .qpy output keeps the circuit exactly)", file=sys.stderr)
                return 3
            with open(a.output, "w") as f:
                f.write(text)
            print(f"output file: read back by Qiskit, the same instructions as the verified circuit bit for bit (written by {writer})")
    if a.report:
        rep = {"backend": dev.name, "input": a.input, "selected": r.strategy, "verified": r.verified, "verification": r.verification,
               "mode": r.mode, "reproducible": r.reproducible,
               "init_map": r.init_map, "final_map": r.final_map, "metrics": r.metrics, "candidates": r.table}
        with open(a.report, "w") as f:
            json.dump(rep, f, indent=1)
    return 0 if (r.verified is True or a.no_verify) else 2


if __name__ == "__main__":
    sys.exit(main_hw())
