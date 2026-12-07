"""Qiskit integration of qoptct (project "qopt"): verified CX/T optimization of Clifford+T circuits.

Two ways to use it::

    # 1. as a transpiler pass
    from qiskit.transpiler import PassManager
    from qoptct.qiskit_qopt import QoptPass
    out = PassManager([QoptPass()]).run(qc)

    # 2. as transpiler stage plugins (entry points "qiskit.transpiler.optimization" and
    #    "qiskit.transpiler.init", both under the name "qoptct")
    from qiskit import transpile
    out = transpile(qc, basis_gates=["h", "x", "s", "sdg", "t", "tdg", "cx"], optimization_method="qoptct")
    out = transpile(qc, basis_gates=[...], init_method="qoptct", optimization_method="qoptct")  # Toffoli level too

How the pass works: the circuit is split into maximal runs of consecutive Clifford+T instructions
(h x z s sdg t tdg cx cz ccx ccz, no classical bits). Every run that contains two-qubit (or larger) gates is
optimized by ``qoptct.optimize_hl`` and replaced only if

* the new run is PROVEN equal to the old one: the exact path-sum prover (``qoptct.verify``, all inputs), else PyZX.
  A numerical check (random states / a floating-point unitary comparison) is NOT a proof; it is accepted only with
  ``require_proof=False`` and is then reported as ``checked-numeric`` in ``QoptPass.last["verification"]``,
* it is strictly cheaper by (CX count, T count, size) than the old run written in Clifford+T,
* every new instruction is allowed by the target / basis gates / coupling map that the pass was given.

Anything else (measurements, barriers, control flow, parametrized or unsupported gates) is left untouched and
splits the runs, so the pass can be applied to any circuit; when nothing applies the circuit is returned
unchanged. For runs on at most 10 qubits the global phase is corrected exactly as well.

``QoptMeasPass`` is the measurement-based variant (Gidney logical AND with measurement-based uncomputation)
for qubits that are known to start in |0>.
"""
import cmath

import numpy as np
from qiskit import QuantumCircuit
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.transpiler.basepasses import TransformationPass
from qiskit.transpiler.preset_passmanagers.plugin import PassManagerStagePlugin

import qoptct

SUP = {"h", "x", "z", "s", "sdg", "t", "tdg", "cx", "cz", "ccx", "ccz"}
MULTI = {"cx", "cz", "ccx", "ccz"}
PHASE_MAX_QUBITS = 10


def _gname(op):
    """Library name of `op` by its CLASS (never by op.name: a user Gate('t') with another definition is not T), else None."""
    from .rot.qasm import std_name
    return std_name(op)


def to_hl(qc):
    """Toffoli-level gate list [(name, (qubit indices))] of `qc`, or None if it contains anything else."""
    hl = []
    for ins in qc.data:
        g = _gname(ins.operation)
        if g not in SUP or ins.clbits or getattr(ins.operation, "params", None):
            return None
        hl.append((g, tuple(qc.find_bit(q).index for q in ins.qubits)))
    return hl


def from_low(n, c):
    qc = QuantumCircuit(n)
    for g, q in c:
        getattr(qc, g)(*q)
    return qc


def _supported(ins):
    op = ins.operation
    return (_gname(op) in SUP and not ins.clbits and not getattr(op, "params", None)
            and getattr(op, "condition", None) is None)


def _cost(c):
    cx = sum(g == "cx" for g, _ in c)
    t = sum(g in ("t", "tdg") for g, _ in c)
    return cx, t, len(c)


class QoptPass(TransformationPass):
    """Verified CX/T optimization of the Clifford+T parts of a circuit.

    Args:
        net: also use neural block resynthesis (needs PyTorch: ``pip install "qoptct[net]"``).
        target: optional :class:`~qiskit.transpiler.Target`; new instructions must be supported by it.
        basis_gates: optional list of allowed gate names (used when no target is given).
        coupling_map: optional :class:`~qiskit.transpiler.CouplingMap` (used when no target is given).
        min_multi: runs with fewer multi-qubit gates than this are not touched (default 1).
        cxpass: also run the optional CX post-pass ``qoptct.contrib.cxpass`` on every optimized run (slower;
            a post-pass result is used only if it is proven equal again). Default False.
        fast: use the ``--fast`` search of qoptct (about ``fast_sec`` work seconds per run, reproducible; default True).
            ``fast=False`` is the slow default mode of the command line.
        fast_sec: work budget of the fast search per run (default 8).
        require_proof: replace a run only if its equality is PROVED (proved-exact / proved-zx); default True.
            With False a result that passed only a numerical check is replaced too (labelled ``checked-numeric``).

    After ``run`` the attribute ``last`` holds a summary: ``runs`` (candidate runs), ``replaced``,
    ``verified`` (True if at least one run was replaced), ``verification`` (the weakest check among the replaced runs:
    proved-exact | proved-zx | checked-numeric; None if nothing was replaced), ``method``,
    ``cx_before``/``cx_after`` and ``t_before``/``t_after`` of the replaced runs, or ``skipped`` with the reason.
    """

    def __init__(self, net=False, target=None, basis_gates=None, coupling_map=None, min_multi=1, cxpass=False,
                 fast=True, fast_sec=None, require_proof=True):
        super().__init__()
        self.net = net
        self.fast = bool(fast) and not net and not cxpass  # --fast has no --net / cxpass
        self.fast_sec = fast_sec
        self.require_proof = require_proof
        self.cxpass = cxpass
        self.target = target
        self.basis = set(basis_gates) if basis_gates else None
        self.cmap = coupling_map
        self.min_multi = min_multi
        self.last = None
        if net:
            qoptct.require_torch()

    # -- target checks ---------------------------------------------------------------------------------------
    def _allowed(self, name, qargs):
        if self.target is not None:
            if name not in self.target.operation_names:
                return False
            return self.target.instruction_supported(name, tuple(qargs))
        if self.basis is not None and name not in self.basis:
            return False
        if self.cmap is not None and len(qargs) == 2:
            return tuple(qargs) in set(self.cmap.get_edges())
        return True

    # -- main ------------------------------------------------------------------------------------------------
    def run(self, dag):
        qc = dag_to_circuit(dag)
        runs, cur = [], []
        for ins in qc.data:
            if _supported(ins):
                cur.append(ins)
            else:
                if cur:
                    runs.append(cur)
                runs.append(ins)
                cur = []
        if cur:
            runs.append(cur)
        cand = [r for r in runs if isinstance(r, list) and sum(_gname(i.operation) in MULTI for i in r) >= self.min_multi]
        if not cand:
            self.last = {"skipped": "no Clifford+T part with multi-qubit gates", "runs": 0, "replaced": 0,
                         "verified": False}
            return dag
        cand_ids = {id(r) for r in cand}
        out = qc.copy_empty_like()
        stats = {"runs": len(cand), "replaced": 0, "method": [], "labels": [], "cx_before": 0, "cx_after": 0,
                 "t_before": 0, "t_after": 0}
        for r in runs:
            if not isinstance(r, list):
                out.append(r.operation, r.qubits, r.clbits)
                continue
            new = self._optimize_run(qc, r, stats) if id(r) in cand_ids else None
            if new is None:
                for ins in r:
                    out.append(ins.operation, ins.qubits, ins.clbits)
            else:
                ops, phase = new
                for g, qs in ops:
                    getattr(out, g)(*qs)
                out.global_phase += phase
        stats["verified"] = stats["replaced"] > 0
        if not stats["replaced"]:
            stats["skipped"] = "no proven improvement"
        stats["method"] = ", ".join(m for m in stats["method"] if m) or None
        weakest = None
        for lab in stats.pop("labels"):
            weakest = lab if weakest is None else qoptct._weaker(weakest, lab)
        stats["verification"] = weakest
        stats["up_to_global_phase"] = bool(stats["replaced"])     # proofs are up to a global phase (AUD1 V3)
        self.last = stats
        if not stats["replaced"]:
            return dag
        return circuit_to_dag(out)

    def _optimize_run(self, qc, run, stats):
        """Optimized replacement [(name, (Qubit, ...))] and global-phase correction for one run, or None."""
        qubits = sorted({q for ins in run for q in ins.qubits}, key=lambda q: qc.find_bit(q).index)
        loc = {q: i for i, q in enumerate(qubits)}
        hl = [(_gname(ins.operation), tuple(loc[q] for q in ins.qubits)) for ins in run]
        n = len(qubits)
        names = [str(i) for i in range(n)]
        import tempfile, shutil, os
        tmp = tempfile.mkdtemp(prefix="qopt_plugin_")
        info = {}
        try:
            ref_path = os.path.join(tmp, "run.qc")  # the original run: the exact prover is fast on it
            qoptct.save_qc(ref_path, names, hl)
            _, ref, best, how = qoptct.optimize_hl(names, hl, self.net, cxpass=self.cxpass, fast=self.fast,
                                                   fast_sec=self.fast_sec, info=info, ref_path=ref_path,
                                                   require_proof=self.require_proof, use_cache=False)
        except ImportError:
            raise
        except Exception:  # never break a transpilation: keep the run as it is
            return None
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        if how is None:
            return None
        label = info.get("verification") or "checked-numeric"
        if self.require_proof and not qoptct.is_proof(label):
            return None
        old_low = [(g, tuple(q)) for g, q in ref]
        if _cost(best) >= _cost(old_low):
            return None
        ops = [(g, tuple(qubits[i] for i in q)) for g, q in best]
        phys = [(g, tuple(qc.find_bit(q).index for q in qs)) for g, qs in ops]
        if not all(self._allowed(g, qs) for g, qs in phys):
            return None
        phase = 0.0
        if n <= PHASE_MAX_QUBITS:
            from qiskit.quantum_info import Operator
            sub = QuantumCircuit(n)
            for g, q in hl:
                getattr(sub, g)(*q)
            u_old = Operator(sub).data
            u_new = Operator(from_low(n, best)).data
            ov = np.vdot(u_new, u_old)  # = tr(U_new^dagger U_old) = e^{i phi} * dim if U_old = e^{i phi} U_new
            if abs(abs(ov) - u_old.shape[0]) > 1e-6:  # must be equal up to a global phase (already proven)
                return None
            phase = cmath.phase(ov)
        cb, tb, _ = _cost(old_low); ca, ta, _ = _cost(best)
        stats["replaced"] += 1; stats["method"].append(how); stats["labels"].append(label)
        stats["cx_before"] += cb; stats["cx_after"] += ca; stats["t_before"] += tb; stats["t_after"] += ta
        return ops, phase


def _default_optimization(cfg, level):
    """Qiskit's own optimization stage for this configuration: the dedicated Clifford+T stage when the basis is
    Clifford+T and the installed Qiskit has it (Qiskit >= 2.1), otherwise the general one."""
    from qiskit.transpiler.preset_passmanagers import builtin_plugins as bp
    try:
        from qiskit.transpiler.passmanager_config import PassManagerCliffordTConfig
        from qiskit.transpiler.preset_passmanagers.common import is_clifford_t_basis
        if is_clifford_t_basis(cfg.basis_gates, cfg.target):
            return bp.OptimizeCliffordTPassManager().pass_manager(
                PassManagerCliffordTConfig._from_legacy_config(cfg), optimization_level=level)
    except (ImportError, AttributeError):
        pass
    return bp.OptimizationPassManager().pass_manager(cfg, level)


class QoptOptimizationPlugin(PassManagerStagePlugin):
    """Optimization-stage plugin ``optimization_method="qoptct"``.

    Runs Qiskit's own optimization stage of the requested level (for a Clifford+T basis the dedicated Clifford+T
    stage of Qiskit >= 2.1; nothing for level 0; level 2 if no level is given) and then
    :class:`QoptPass` restricted to the target / basis gates / coupling map of the transpilation, so the output
    stays valid for the backend. Parts of the circuit that are not in Clifford+T are left to Qiskit.
    """

    def pass_manager(self, pass_manager_config, optimization_level=None):
        from qiskit.transpiler import PassManager
        level = 2 if optimization_level is None else optimization_level
        pm = _default_optimization(pass_manager_config, level) or PassManager()
        pm.append(QoptPass(target=pass_manager_config.target,
                           basis_gates=pass_manager_config.basis_gates,
                           coupling_map=pass_manager_config.coupling_map))
        return pm


def _default_init(cfg, level):
    """Qiskit's own init stage for this configuration (dedicated Clifford+T variant when available)."""
    from qiskit.transpiler.preset_passmanagers import builtin_plugins as bp
    try:
        from qiskit.transpiler.passmanager_config import PassManagerCliffordTConfig
        from qiskit.transpiler.preset_passmanagers.common import is_clifford_t_basis
        if is_clifford_t_basis(cfg.basis_gates, cfg.target):
            return bp.CliffordTInitPassManager().pass_manager(
                PassManagerCliffordTConfig._from_legacy_config(cfg), optimization_level=level)
    except (ImportError, AttributeError):
        pass
    return bp.DefaultInitPassManager().pass_manager(cfg, level)


class QoptInitPlugin(PassManagerStagePlugin):
    """Init-stage plugin ``init_method="qoptct"`` (optional companion of the optimization plugin).

    Runs :class:`QoptPass` on the circuit as the user wrote it, i.e. still at the Toffoli level (ccx, ccz, cx, ...),
    BEFORE Qiskit decomposes the Toffolis; this is where qopt's rewriting programs find most savings. No
    layout exists yet, so the pass is unconstrained here; Qiskit's own init stage, layout, routing and
    translation follow as usual. Use it together with the optimization plugin::

        transpile(qc, basis_gates=..., init_method="qoptct", optimization_method="qoptct")
    """

    def pass_manager(self, pass_manager_config, optimization_level=None):
        from qiskit.transpiler import PassManager
        level = 2 if optimization_level is None else optimization_level
        pm = PassManager([QoptPass()])
        default = _default_init(pass_manager_config, level)
        if default is not None:
            pm.append(default.to_flow_controller())
        return pm


class QoptMeasPass(TransformationPass):
    """Measurement-based mode: Gidney logical AND with measurement-based uncomputation.

    ``ancillas`` are indices of qubits that are guaranteed to be |0> at the input. A Toffoli into a clean qubit
    costs 4 T; erasing a known product a*b becomes measure + if_test(cz, x). Proof: GF(2) tracking or a
    simulation with measurements (gidney.py). The whole circuit must consist of the gates listed in ``SUP``.
    If the result is not proven or the T count does not drop, the circuit is returned unchanged.
    """

    def __init__(self, ancillas):
        super().__init__(); self.anc = set(ancillas); self.last = None

    def run(self, dag):
        import gidney, evo_lib
        from qiskit import ClassicalRegister
        qc = dag_to_circuit(dag); hl = to_hl(qc)
        if not hl:
            self.last = {"skipped": "unsupported instructions"}; return dag
        n = qc.num_qubits; hl = evo_lib.fold_h(hl)
        items, r1, r2 = gidney.transform(hl, n, self.anc)
        if not (r1 or r2):
            self.last = {"skipped": "no logical-AND sites"}; return dag
        import meas_portfolio
        names = [str(i) for i in range(n)]
        low = meas_portfolio.build_low(names, items, n)
        ok = gidney.anf_check(items, n, self.anc)
        if ok is None:
            ok = gidney.verify(to_hl(qc), low, n, self.anc)
        T = sum(evo_lib.tcount(s) for s, _ in low); T0 = sum(g in ("t", "tdg") for g, _ in evo_lib.lower_std(to_hl(qc)))
        self.last = {"t_before": T0, "t_after": T, "verified": ok, "measurements": r2}
        if ok is not True or T >= T0:
            return dag
        out = QuantumCircuit(n); creg = ClassicalRegister(max(r2, 1), "m"); out.add_register(creg); k = 0
        for seg, mz in low:
            for g, q in seg: getattr(out, g)(*q)
            if mz:
                a, b, t = mz; out.measure(t, creg[k])
                with out.if_test((creg[k], 1)):
                    out.cz(a, b); out.x(t)
                k += 1
        return circuit_to_dag(out)


# ======================================================================================= rotations (qoptct.rot)
class QoptRotPass(TransformationPass):
    """Rotation optimizer: circuits with Rz(theta), P, Rx, Ry, U, CP, CRZ ... and free Parameters are NOT walls.

    Maximal runs of gates that qoptct.rot understands (everything except measurements, resets, control flow, unknown
    gates, barriers) are read with EXACT angles (a Parameter stays a symbol), optimized (phase folding, Clifford
    angles cleaned, inverse neighbours cancelled, CX pass) and replaced ONLY if

    * the circuit that is really returned (read back from the new Qiskit objects, every float read as the exact double)
      is PROVED equal to the old run for every value of every Parameter, up to a RIGOROUS bound eps (qoptct.rot.epsilon:
      exact twin proved by qoptct.rot.sympath / pauliframe + interval bound of the float angles + the cost of reading
      floats near pi*p/2^k as exact multiples).  Label ``proved-exact`` only when that bound is 0, else
      ``proved-within-eps`` with the number in ``last["epsilon"]`` (sum over all replaced runs; every run is replaced only
      while the running sum stays <= ``max_eps``, default 1e-12).  No rigorous bound (e.g. a Parameter coefficient that is
      not exactly representable) -> not proved -> the run is left alone;
      with ``require_proof=False`` a run that is only checked numerically (Operator on random parameter values, at most
      10 qubits) is replaced too and labelled ``checked-numeric``,
    * it is strictly cheaper by (CX, non-Clifford rotations, size).

    Parameters are kept as Parameters of the same names.  Floats within 32 ulp of a multiple of pi/2^k are read as that
    exact multiple (``last["input_snapped"]`` counts them; the cost of that reading is part of eps).

    Args:
        fast: work budget per run (default True): CX pass work 5e6 units, proof 10 s.  False: 5e7 units, proof 60 s.
        require_proof: default True (proved-exact / proved-within-eps only).
        max_eps: largest accepted total bound (decimal text or number; default 1e-12).
        cx: run the CX pass (default True).
        max_gates: runs longer than this are left alone (default 200000).
    After ``run``: ``last`` with runs, replaced, verified, verification (weakest label among replaced runs, None if
    nothing replaced), up_to_global_phase, cx_before/cx_after, arbitrary_before/arbitrary_after, t_before/t_after, input_snapped.
    """

    def __init__(self, fast=True, require_proof=True, cx=True, max_gates=200000, proof_sec=None, work=None,
                 max_eps="1e-12"):
        super().__init__()
        from .rot.epsilon import to_fraction
        self.max_eps = to_fraction(max_eps)
        self.fast = bool(fast)
        self.require_proof = require_proof
        self.cx = cx
        self.max_gates = max_gates
        self.proof_sec = proof_sec if proof_sec is not None else (10.0 if fast else 60.0)
        self.work = work if work is not None else (5e6 if fast else 5e7)
        self.last = None

    @staticmethod
    def _ok(ins):
        from .rot.qasm import GATES, _special_kind, std_name
        op = ins.operation
        if ins.clbits or getattr(op, "condition", None) is not None or getattr(op, "blocks", None):
            return False
        if _special_kind(op) == "global_phase":
            return True
        return std_name(op) in GATES      # by exact Qiskit class; a user gate is a wall (never trusted by name)

    def run(self, dag):
        from fractions import Fraction
        from .rot.epsilon import upper_float
        qc = dag_to_circuit(dag)
        stats = {"runs": 0, "replaced": 0, "labels": [], "cx_before": 0, "cx_after": 0, "arbitrary_before": 0,
                 "arbitrary_after": 0, "t_before": 0, "t_after": 0, "input_snapped": 0, "unknown": 0, "skipped_runs": 0,
                 "_eps": Fraction(0), "eps_runs": []}
        runs, cur = [], []
        for ins in qc.data:
            if self._ok(ins):
                cur.append(ins)
            else:
                if cur:
                    runs.append(cur)
                runs.append(ins)
                cur = []
        if cur:
            runs.append(cur)
        out = qc.copy_empty_like()
        for r in runs:
            if not isinstance(r, list):
                out.append(r.operation, r.qubits, r.clbits)
                continue
            stats["runs"] += 1
            new = None
            try:
                new = self._rot_run(qc, r, stats)
            except ImportError:
                raise
            except Exception:           # never break a transpilation: keep the run as it is
                stats["skipped_runs"] += 1
            if new is None:
                for ins in r:
                    out.append(ins.operation, ins.qubits, ins.clbits)
            else:
                sub, qubits = new
                for ins in sub.data:
                    out.append(ins.operation, [qubits[sub.find_bit(q).index] for q in ins.qubits])
                out.global_phase = out.global_phase + sub.global_phase
        stats["verified"] = stats["replaced"] > 0
        if not stats["replaced"]:
            stats["skipped"] = "no proven improvement"
        weakest = None
        for lab in stats.pop("labels"):
            weakest = lab if weakest is None else qoptct._weaker(weakest, lab)
        stats["verification"] = weakest
        stats["epsilon"] = upper_float(stats.pop("_eps"))     # rigorous total bound (operator norm, up to global phase)
        stats["max_eps"] = upper_float(self.max_eps)
        self.last = stats
        if not stats["replaced"]:
            return dag
        return circuit_to_dag(out)

    def _rot_run(self, qc, run, stats):
        from .rot.cli import counts
        from .rot.opt import name_gates, optimize_prims
        from .rot.qasm import from_qiskit_circ, prims_to_circ, to_qiskit_circ
        from .rot.sympath import prove
        if len(run) > self.max_gates:
            stats["skipped_runs"] += 1
            return None
        qubits = sorted({q for ins in run for q in ins.qubits}, key=lambda q: qc.find_bit(q).index)
        if not qubits:
            return None
        loc = {q: i for i, q in enumerate(qubits)}
        sub = QuantumCircuit(len(qubits))
        for ins in run:
            sub.append(ins.operation, [sub.qubits[loc[q]] for q in ins.qubits])
        circ = from_qiskit_circ(sub, snap=True)
        stats["input_snapped"] += circ.rec.get("n_float", 0)
        n, prims = circ.prims()
        newp = optimize_prims(n, prims, cx=self.cx, work=self.work)
        b, a = counts(prims), counts(newp)
        cb = (b["cx_total"], b["arbitrary"] + b["t_like"], len(prims))
        ca = (a["cx_total"], a["arbitrary"] + a["t_like"], len(newp))
        if not ca < cb or a["cx_total"] > b["cx_total"] or a["arbitrary"] > b["arbitrary"]:
            return None
        oc = prims_to_circ(n, newp, "p", circ.params, None, [], 0)
        oc.gates = name_gates(oc.gates)
        syms = {p.name: p for p in qc.parameters}
        new = to_qiskit_circ(oc, symbols=syms)
        # PROOF (M4: strict).  (1) exact twin: the circuit written by the optimizer with EXACT angles is PROVED equal to
        # the old run (as the optimizer read it, floats near pi*p/2^k snapped) for every value of every Parameter.
        # (2) rigorous bound (qoptct.rot.epsilon): input reading cost (snapped vs exact doubles) + distance between the
        # Qiskit circuit that is really returned (read back, exact doubles) and the exact twin.  Parameter coefficients
        # must agree exactly (otherwise no bound).  proved-exact only when the total bound is 0, otherwise
        # proved-within-eps with the number eps; accepted only while the running total over all runs stays <= max_eps.
        from fractions import Fraction
        from .rot.epsilon import (TwinMismatch, add_proof_bound, bound_pairs, prove_twin, strip_gph, upper_float)
        _, wprims = oc.prims()
        eps_run, r = None, {"verdict": "UNKNOWN"}
        try:
            ref_x = from_qiskit_circ(sub, snap=False)
            real = from_qiskit_circ(new, snap=False)
            _, p_ref_x = ref_x.prims()
            _, p_real = real.prims()
            b_ref, _ = bound_pairs(strip_gph(p_ref_x), strip_gph(prims))
            b_out, _ = bound_pairs(strip_gph(p_real), strip_gph(wprims))
            r = prove_twin(n, wprims, prims, self.proof_sec)
            verdict, eps_run = add_proof_bound(r, b_ref + b_out)
            if verdict != "PROVED":
                eps_run = None
        except TwinMismatch:
            stats["bridge_failed"] = stats.get("bridge_failed", 0) + 1
            eps_run = None
        if eps_run is not None:
            if stats["_eps"] + eps_run > self.max_eps:
                stats["eps_refused"] = stats.get("eps_refused", 0) + 1
                eps_run = None
        if eps_run is not None:
            label = "proved-exact" if eps_run == 0 else "proved-within-eps"
            gz = r.get("global_phase_zero") is True and eps_run == 0 and r.get("verdict") == "PROVED"
            stats["_eps"] += eps_run
            stats["eps_runs"].append(upper_float(eps_run))
        elif not self.require_proof and n <= PHASE_MAX_QUBITS and self._numeric_equal(sub, new):
            label, gz = "checked-numeric", False
        else:
            if r["verdict"] != "PROVED":
                stats["unknown"] += 1
            return None
        stats["labels"].append(label)
        stats["replaced"] += 1
        stats["up_to_global_phase"] = stats.get("up_to_global_phase", False) or not gz
        stats["cx_before"] += b["cx_total"]; stats["cx_after"] += a["cx_total"]
        stats["arbitrary_before"] += b["arbitrary"]; stats["arbitrary_after"] += a["arbitrary"]
        stats["t_before"] += b["t_like"]; stats["t_after"] += a["t_like"]
        return new, qubits

    @staticmethod
    def _numeric_equal(old, new, trials=2):
        import random
        from qiskit.quantum_info import Operator
        rng = random.Random(1)
        for _ in range(trials):
            bind = {p: rng.uniform(-3, 3) for p in set(old.parameters) | set(new.parameters)}
            A = Operator(old.assign_parameters(bind) if bind else old).data
            B = Operator(new.assign_parameters(bind) if bind else new).data
            k = np.argmax(np.abs(A))
            ph = B.flat[k] / A.flat[k]
            if abs(abs(ph) - 1) > 1e-8 or not np.allclose(B, ph * A, atol=1e-8):
                return False
        return True

