"""``compile_hw``: compile a logical circuit for a noisy IBM-like device and pick the best verified candidate.

Candidates (a portfolio, as everywhere in qoptct; every candidate that may be returned is verified):

* ``qiskit``       -- Qiskit ``transpile(optimization_level=3)`` (the reference; one run per seed),
* ``qopt+qiskit``  -- qoptct's proven CX/T optimization of the Clifford+T parts first, then Qiskit O3,
* ``hw``           -- the qoptct router (commutation-aware, SWAP absorption, calibration-weighted; router.py)
                      with layout search, then block consolidation / native synthesis / Qiskit's O3 optimization
                      stage and a calibration-aware relocation of the used region,
* ``qopt+hw``      -- the same router on the qoptct-optimized logical circuit.

The winner is the candidate with the highest expected fidelity from the calibration data (metrics.py); with
``objective="twoq"`` or ``"depth"`` the smallest two-qubit count / depth instead.
"""
import time
import random
from dataclasses import dataclass, field

from qiskit import QuantumCircuit, transpile

from .device import Device
from ..rot.qasm import _special_kind as _kind, std_name as _std
from .metrics import analyze
from .check import verify_compiled, maps_from_transpiled
from .formal import verify_formal, is_proof
from . import router as R

_PM = {}

# Work budget of the fast mode: the router search is counted in model seconds (TRIAL_UNIT per routed node and
# routing pass), not by the clock, so the same input gives the same circuit whatever the load of the machine.
# WALL_HITS collects the emergency wall-clock stops that fired in this run (then the result is not reproducible).
TRIAL_UNIT = 4.0e-5       # model seconds per node and routing pass (calibrated in work/HW2/calib_unit.py)
MIN_TRIALS = 12
WORK_CAP_FACTOR = 6.0
WALL_SLACK = 5.0          # seconds added to the emergency wall cap
FAST_ROUTE_WORK = 4.0     # model seconds of router search per logical variant in fast mode
FAST_QOPT_WORK = 3.0      # work seconds of the logical qoptct step per run in fast mode
FAST_QOPT_CAP = 10.0      # emergency wall cap of the whole logical step in fast mode
FAST_SEEDS = 3
WALL_HITS = []


def _stages(dev):
    if id(dev) not in _PM:
        from qiskit.transpiler import generate_preset_pass_manager, PassManager
        from qiskit.transpiler.passes import (ConsolidateBlocks, UnitarySynthesis, Optimize1qGatesDecomposition,
                                              CommutativeCancellation, RemoveIdentityEquivalent, GateDirection)
        t = dev.target
        pm = generate_preset_pass_manager(3, dev.backend, seed_transpiler=0)
        pre = PassManager([ConsolidateBlocks(target=t, force_consolidate=True), UnitarySynthesis(target=t)])
        loop = PassManager([ConsolidateBlocks(target=t), UnitarySynthesis(target=t), RemoveIdentityEquivalent(target=t),
                            Optimize1qGatesDecomposition(target=t), CommutativeCancellation(target=t),
                            GateDirection(None, target=t), Optimize1qGatesDecomposition(target=t)])
        _PM[id(dev)] = (pre, pm.translation, loop)
    return _PM[id(dev)]


def _opt_loop(circ, loop):
    """Qiskit's level-3 optimization loop (same passes, run to a fixed point of (size, depth)); no layout change."""
    prev = None
    for _ in range(10):
        circ = loop.run(circ)
        cur = (circ.size(), circ.depth())
        if cur == prev:
            break
        prev = cur
    return circ


def flatten(qc):
    """(circuit of one-/two-qubit gates without SWAPs, wire): higher gates are expanded through their definitions and
    SWAP gates are removed by relabelling; the state of input wire i ends on wire ``wire[i]`` of the result."""
    n = qc.num_qubits
    out = QuantumCircuit(n, global_phase=qc.global_phase)
    wire = list(range(n))

    # SWAP elision: a gate addressed to original wire w acts on the wire that currently holds w's state
    def rec_top(circ):
        for ins in circ.data:
            op = ins.operation
            if _kind(op) in ("barrier", "delay"):
                continue
            if ins.clbits or _kind(op) in ("measure", "reset") or getattr(op, "condition", None) is not None:
                raise ValueError("compile_hw needs a unitary circuit (no measurements / classical control); "
                                 "remove final measurements first (QuantumCircuit.remove_final_measurements)")
            qs = [wire[circ.find_bit(q).index] for q in ins.qubits]
            if _std(op) == "swap":
                a, b = (circ.find_bit(q).index for q in ins.qubits)
                wire[a], wire[b] = wire[b], wire[a]
                continue
            sub = QuantumCircuit(op.num_qubits)
            sub.append(op, range(op.num_qubits))
            _expand(sub, qs, out)

    rec_top(qc)
    return out, wire


def _expand(circ, qmap, out):
    for ins in circ.data:
        op = ins.operation
        if _kind(op) in ("barrier", "delay"):
            continue
        qs = [qmap[circ.find_bit(q).index] for q in ins.qubits]
        if op.num_qubits <= 2:
            try:
                op.to_matrix()
                out.append(op, qs)
                continue
            except Exception:
                pass
        d = op.definition
        if d is None:
            raise ValueError(f"cannot expand gate {op.name}")
        out.global_phase += d.global_phase
        _expand(d, qs, out)


def cleanup(qc):
    """Light logical clean-up that keeps the gate structure visible to the router (inverse pairs, commuting
    cancellations)."""
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import InverseCancellation, CommutativeCancellation
    from qiskit.circuit.library import CXGate, CZGate, HGate, XGate, ZGate, SGate, SdgGate, TGate, TdgGate
    pm = PassManager([InverseCancellation([CXGate(), CZGate(), HGate(), XGate(), ZGate(), (SGate(), SdgGate()),
                                           (TGate(), TdgGate())]), CommutativeCancellation()])
    try:
        return pm.run(pm.run(qc))
    except Exception:
        return qc


def qopt_logical(qc, seconds=60.0, cxpass=False, fast_sec=None):
    """qoptct's proven CX/T optimization of the Clifford+T parts of a logical circuit (QoptPass), limited to about
    ``seconds`` (the searches stop there and return the best proven result so far; a hard stop follows at twice the
    time).  Returns (circuit, info); the circuit is the input itself when nothing was improved."""
    from qiskit.transpiler import PassManager
    import qoptct
    from qoptct import qopt_core
    from qoptct.qiskit_qopt import QoptPass
    p = QoptPass(cxpass=cxpass, fast_sec=fast_sec)
    old = qopt_core._END
    qopt_core._END = time.time() + seconds
    try:
        out = qoptct.limited(2 * seconds, lambda: PassManager([p]).run(qc))
    except qopt_core._TO:
        return qc, {"skipped": f"time limit ({seconds:g} s)"}
    finally:
        qopt_core._END = old
    return out, (p.last or {})


def best_logical(qc, budget=60.0, eps="1e-9"):
    """T1 `rot optimize --best` on the logical circuit (proved optimizer + certified 2-qubit block resynthesis to a fixed point +
    merged single-qubit runs + commutation scheduling) -> equivalent logical circuit, or None when ``qoptct.rot.best`` is not part of
    this build (it comes with branch t1), the circuit cannot be written as OpenQASM 2, or nothing proved is better.  The result
    enters ``compile_hw`` as an alternative logical circuit and is verified end to end against ``qc`` like everything else."""
    try:
        from ..rot.best import optimize_best_text
        from ..rot.blocks import read_text
        from qiskit import qasm2
        text = qasm2.dumps(qc)
        out_text, rep = optimize_best_text(text, None, budget, eps)
    except Exception:
        return None
    if out_text is None or rep.get("status") not in ("PROVED", "PROVED-WITHIN-EPS") or out_text == text:
        return None
    try:
        alt = read_text(out_text)
    except Exception:
        return None
    return alt if alt.num_qubits == qc.num_qubits else None


def finish(circ, dev):
    """Routed circuit with SWAPs (physical qubits) -> native gates: block consolidation, exact two-qubit synthesis,
    translation and Qiskit's level-3 optimization loop.  The qubit mapping is not changed."""
    pre, tr, opt = _stages(dev)
    return _opt_loop(tr.run(pre.run(circ)), opt)


def valid_for(circ, dev):
    t = dev.target
    for ins in circ.data:
        name = ins.operation.name
        if name in ("barrier", "delay"):
            continue
        if not t.instruction_supported(name, tuple(circ.find_bit(q).index for q in ins.qubits)):
            return False
    return True


def relocate(circ, init_map, final_map, dev, max_maps=3000, seconds=5.0, rerank=16):
    """Move the compiled circuit to the isomorphic region of the device with the best expected fidelity
    (same idea as Qiskit's VF2PostLayout, scored with metrics.analyze terms).  Returns (circ, init, final)."""
    import math
    import rustworkx as rx
    use2, use1 = {}, {}
    for ins in circ.data:
        qs = [circ.find_bit(q).index for q in ins.qubits]
        if len(qs) == 2:
            k = (min(qs), max(qs))
            use2[k] = use2.get(k, 0) + 1
        elif ins.operation.name not in ("rz", "barrier", "delay"):
            use1[qs[0]] = use1.get(qs[0], 0) + 1
    nodes = sorted({q for e in use2 for q in e} | set(use1) | set(init_map) | set(final_map))
    if not use2:
        return circ, init_map, final_map
    idx = {p: i for i, p in enumerate(nodes)}
    g = rx.PyGraph()
    g.add_nodes_from(nodes)
    g.add_edges_from_no_data([(idx[a], idx[b]) for a, b in use2])
    fin = set(final_map)
    dir_needed = dev.twoq == "ecr"

    def score(m):  # m: used physical -> new physical
        s = 0.0
        for (a, b), c in use2.items():
            k = (min(m[a], m[b]), max(m[a], m[b]))
            if k not in dev.edges:
                return math.inf
            s += c * dev.elog[k]
        for a, c in use1.items():
            s += c * -math.log(max(1e-9, 1 - dev.err1[m[a]]))
        for a in fin:
            s += -math.log(max(1e-9, 1 - dev.ro_err[m[a]]))
        return s

    ident = {p: p for p in nodes}
    best, bs = ident, score(ident)
    t0 = time.time()
    good = rx.PyGraph()
    good.add_nodes_from(range(dev.n))
    good.add_edges_from_no_data(sorted(dev.edges))
    cnt = 0
    pool = []
    for mp in rx.vf2_mapping(good, g, subgraph=True, induced=False, id_order=False):
        m = {nodes[j]: i for i, j in mp.items()}
        s = score(m)
        if s < math.inf:
            pool.append((s, cnt, m))
        if s < bs - 1e-12:
            best, bs = m, s
        cnt += 1
        if cnt >= max_maps:
            break
        if time.time() - t0 > seconds:
            WALL_HITS.append("relocate")  # emergency stop: the run is no longer reproducible
            break
    if rerank and pool:
        # exact re-ranking (idle decoherence and readout included) of the best few mappings by the cheap score
        def relabel(m):
            o = QuantumCircuit(dev.n, global_phase=circ.global_phase)
            for ins in circ.data:
                o.append(ins.operation, [m[circ.find_bit(q).index] for q in ins.qubits])
            return o
        from .metrics import analyze as _an
        cand = [m for _, _, m in sorted(pool, key=lambda x: (x[0], x[1]))[:rerank]] + [ident]
        bf = -1.0
        for m in cand:
            f = _an(relabel(m), dev, [m[p] for p in final_map])["fid"]
            if f > bf + 1e-12:
                best, bf = m, f
    if best is ident:
        return circ, init_map, final_map
    out = QuantumCircuit(dev.n, global_phase=circ.global_phase)
    for ins in circ.data:
        out.append(ins.operation, [best[circ.find_bit(q).index] for q in ins.qubits])
    if dir_needed and not valid_for(out, dev):
        _, tr, opt = _stages(dev)
        out = _opt_loop(tr.run(out), opt)
    return out, [best[p] for p in init_map], [best[p] for p in final_map]


@dataclass
class Cand:
    name: str
    circuit: QuantumCircuit
    init_map: list
    final_map: list
    metrics: dict
    seconds: float = 0.0
    verified: object = None
    note: str = ""
    verification: str = None


@dataclass
class HwResult:
    circuit: QuantumCircuit
    init_map: list
    final_map: list
    metrics: dict
    strategy: str
    verified: object
    candidates: list = field(default_factory=list)
    best: dict = field(default_factory=dict)   # best candidate per strategy
    logical: QuantumCircuit = None
    verification: str = None   # checked-qcec | checked-numeric | unverified
    reproducible: bool = False  # fast mode without an emergency wall-clock stop
    mode: str = "fast"
    refuted: list = field(default_factory=list)  # strategies whose best candidate failed the check (dropped)

    @property
    def table(self):
        rows = []
        for c in self.candidates:
            m = c.metrics
            rows.append({"strategy": c.name, "twoq": m["twoq"], "depth": m["depth"], "depth2q": m["depth2q"],
                         "fid": m["fid"], "esp": m["esp"], "duration_us": m["duration_us"],
                         "verified": c.verified, "verification": c.verification, "seconds": round(c.seconds, 2), "note": c.note})
        return rows


def qiskit_o3(qc, dev, seed=0, name="qiskit"):
    t0 = time.time()
    tc = transpile(qc, dev.backend, optimization_level=3, seed_transpiler=seed)
    init, fin = maps_from_transpiled(tc, qc.num_qubits)
    return Cand(name, tc, init, fin, analyze(tc, dev, fin), time.time() - t0, note=f"seed={seed}")


def _key(objective):
    if objective == "twoq":
        return lambda c: (c.metrics["twoq"], c.metrics["depth2q"], -c.metrics["fid"])
    if objective == "depth":
        return lambda c: (c.metrics["depth2q"], c.metrics["twoq"], -c.metrics["fid"])
    if objective == "balanced":
        return lambda c: (c.metrics["twoq"] + c.metrics["depth2q"], -c.metrics["fid"])
    return lambda c: (-c.metrics["fid"], c.metrics["twoq"])


VARIANTS = {
    # name: (commutation-aware dependencies, Params keywords)
    "absorb": (True, dict(mu=1.0, floating=False, tau=None)),
    "float": (True, dict(mu=1.0, floating=True, tau=None)),
    "mirror": (True, dict(mu=1.0, floating=True, tau=0.0)),
    "mirror+": (True, dict(mu=1.0, floating=True, tau=1.5)),
    "mirror/2": (True, dict(mu=0.5, floating=True, tau=0.0)),
    "strict": (False, dict(mu=1.0, floating=False, tau=None)),
    "sabre": (False, dict(mu=0.0, floating=False, tau=None)),
}
LAYOUTS = (("greedy", 2), ("greedy", 1), ("line", 0), ("chain", 0), ("chain", 1))


def route_hw(qc, dev, layouts=(), seconds=20.0, trials=None, seed=0, top=6, name="hw", variants=None, noise=True,
             do_relocate=True, objective="fid", log=None, work=None, rebuild=True):
    """Candidates of the qoptct router for the logical circuit ``qc`` (any gates; flattened here).

    The search is a small bandit over (router variant, initial-layout kind): every arm is tried once, then most
    trials go to the arms with the best results so far.  Layout kinds: ``greedy`` (interaction-graph placement on a
    good region, refined by forward/backward routing passes), ``line`` (logical qubits in index order on a low-error
    path of the device -- the natural layout of QFT-like and all-to-all circuits), ``chain`` (order from the
    interaction graph on such a path), ``given`` (the layouts passed in, e.g. those found by Qiskit).
    The ``top`` routed circuits (router's own cost estimate) are finished to native gates and scored."""
    t_start = time.time()
    flat, wire = flatten(qc)
    flat = cleanup(flat)
    nl = flat.num_qubits
    sets = {}

    def nodeset(commute):
        if commute not in sets:
            nodes = R.to_nodes(flat, commute=commute)
            rn = R.reverse_nodes(nodes)
            sets[commute] = (nodes, R.build_dag(nodes, nl), rn, R.build_dag(rn, nl))
        return sets[commute]

    nodes = nodeset(True)[0]
    if not any(nd.two for nd in nodes):
        return []
    adj = R.interaction(nodes, nl)
    rng = random.Random(seed)
    paths = [pth for pth in (R.find_path(dev, nl, rng, tries=30) for _ in range(4)) if pth]
    lay_list = [list(l) for l in layouts]
    vnames = list(variants or VARIANTS)
    arms = []
    for v in vnames:
        for kind, ref in LAYOUTS:
            if kind in ("line", "chain") and not paths:
                continue
            arms.append([v, kind, ref, None, 0])     # variant, layout kind, refinement passes, best cost, pulls
        for ref in (0, 1):
            if lay_list:
                arms.append([v, "given", ref, None, 0])
    routed = []
    n_tr = 0
    spent = 0.0
    given_i = 0
    while True:
        if n_tr < len(arms):
            arm = arms[n_tr]
        else:
            ranked = sorted(arms, key=lambda x: (x[3] is None, x[3]))
            r = rng.random()
            arm = ranked[0] if r < 0.45 else rng.choice(ranked[:5]) if r < 0.85 else rng.choice(arms)
        v, kind, ref = arm[0], arm[1], arm[2]
        commute, kw = VARIANTS[v]
        nodes, dag, rnodes, rdag = nodeset(commute)
        par = R.Params(noise=noise and rng.random() < 0.4, seed=seed * 100003 + n_tr, w_ext=rng.choice((0.25, 0.5, 0.5, 1.0)),
                       ext=rng.choice((20, 20, 40)), near=rng.choice((0.0, 0.0, 1.0)) if kw["tau"] is None else 0.0, **kw)
        if kind == "greedy":
            l0 = R.greedy_layout(adj, dev, rng)
        elif kind == "line":
            l0 = R.line_layout(list(range(nl)), rng.choice(paths))
            if rng.random() < 0.3:
                l0 = R.line_layout(list(range(nl))[::-1], rng.choice(paths))
        elif kind == "chain":
            l0 = R.line_layout(R.linear_order(adj, rng), rng.choice(paths))
        else:
            l0 = lay_list[given_i % len(lay_list)]
            given_i += 1
        arm[4] += 1
        try:
            l = list(l0)
            for _ in range(ref):
                lf = R.route(nodes, dag, dev, l, par, want_ops=False)[1]
                l = R.route(rnodes, rdag, dev, lf, par, want_ops=False)[1]
            ops, lf, cost, nsw, wlog = R.route(nodes, dag, dev, l, par)
            routed.append((cost, n_tr, ops, l, lf, par, nsw, commute, f"{v}/{kind}{ref}/n{int(par.noise)}", wlog))
            if arm[3] is None or cost < arm[3]:
                arm[3] = cost
        except RuntimeError as e:
            if log:
                log(f"router trial failed: {e}")
        n_tr += 1
        spent += TRIAL_UNIT * len(nodes) * (1 + 2 * ref)
        if trials is not None and n_tr >= trials:
            break
        if work is not None:  # reproducible budget: model seconds, not the clock (the wall cap is only an emergency stop)
            if spent >= work and n_tr >= MIN_TRIALS:
                break
            if time.time() - t_start > WORK_CAP_FACTOR * work + WALL_SLACK:
                WALL_HITS.append("router")
                break
        elif trials is None and time.time() - t_start > seconds and n_tr >= 2:
            break
        if n_tr >= 20000:
            break
    t_route = time.time() - t_start
    # finish the best trials by gate count and the best by calibration-weighted cost (different trials in general)
    by_n = sorted(routed, key=lambda r: (r[0], r[9], r[1]))
    by_w = sorted(routed, key=lambda r: (r[9], r[0], r[1]))
    order = []
    for k in range(len(routed)):
        order.append(by_n[k]); order.append(by_w[k])
    cands = []
    seen = set()
    n_base = 0
    for cost, tid, ops, l, lf, par, nsw, commute, arm_name, wlog in order:
        if tid in seen:
            continue
        sig = (cost, nsw, tuple(l))
        seen.add(tid)
        if sig in seen:
            continue
        seen.add(sig)
        raw = R.to_circuit(nodeset(commute)[0], ops, dev.n)
        circ = finish(raw, dev)
        init, fin = list(l), [lf[wire[i]] for i in range(nl)]
        variants = [(name, circ, "")]
        if rebuild:   # HW3: qoptct's proved text optimizer on the routed circuit (SWAPs still visible), then the native finish
            from .native import rebuild_routed
            rb, rinfo = rebuild_routed(raw, dev, init, fin, objective)
            if rb is not None:
                try:
                    c2 = finish(rb, dev)
                    if valid_for(c2, dev):
                        variants.append((name + "+blk", c2, f"; blk-text={rinfo.get('text_status')}"))
                except Exception as e:
                    if log:
                        log(f"routed rebuild failed: {type(e).__name__}: {e}")
        n_base += 1
        for vname, vc, vnote in variants:
            ci, cf = init, fin
            if do_relocate:
                vc, ci, cf = relocate(vc, init, fin, dev)
            cands.append(Cand(vname, vc, ci, cf, analyze(vc, dev, cf), 0.0,
                              note=f"{arm_name}; swaps={nsw}; est={cost}; trials={n_tr}; route_s={t_route:.0f}{vnote}"))
        if n_base >= top:
            break
    total = time.time() - t_start
    for c in cands:
        c.seconds = total
    cands.sort(key=_key(objective))
    return cands


class HwUnverified(ValueError):
    """No candidate could be verified (e.g. more used qubits than the checker supports) and ``allow_unverified`` is off."""


def compile_hw(qc, backend, seeds=None, seconds=None, trials=None, objective="fid", strategies=None, verify=True,
               max_verify_qubits=24, qopt=True, qopt_seconds=None, alternatives=(), log=None, mode="fast",
               require_proof=False, formal_qubits=12, allow_unverified=False, verify_all=False, require_qcec=False,
               rebuild=True, use_best=False, rigorous=True):
    """Compile the unitary circuit ``qc`` for ``backend`` (name, backend object or :class:`Device`).

    mode: ``"fast"`` (default) -- a reproducible work budget (Qiskit O3 for 3 seeds, router search of about
    ``FAST_ROUTE_WORK`` model seconds per logical variant, qoptct logical step with ``FAST_QOPT_WORK`` work seconds;
    about 10 s per circuit on an idle machine; the same input gives the same circuit unless an emergency wall-clock cap
    fires, see ``HwResult.reproducible``); ``"deep"`` -- the old wall-clock budgets (``seconds`` 20 per variant,
    ``qopt_seconds`` 60, seeds (0,)).  Explicit ``seconds`` / ``trials`` / ``qopt_seconds`` / ``seeds`` always win.
    rigorous (HW3, default on): try the rigorous rot proof (label ``proved-within-eps``, up to 16 used qubits) before QCEC / numbers.
    use_best (HW3, needs ``qoptct.rot.best`` of branch t1): add T1's ``--best`` result of the logical circuit as an alternative.
    rebuild (HW3): also try qoptct's proved text optimizer on the routed circuit and on the native circuit (candidates named
    ``...+blk``; each is verified end to end like all others).
    strategies: subset of ("qiskit", "qopt+qiskit", "hw", "qopt+hw"); default all (the qopt variants only when the
    circuit has Clifford+T parts that qoptct improves).
    alternatives: equivalent logical circuits (same qubit order) to compile as well; they enter as "qopt+qiskit" /
    "qopt+hw" candidates and are verified against ``qc`` like everything else.
    Verification (``verify=True``): candidates are checked best-first by :func:`qoptct.hw.formal.verify_formal`
    (formal QCEC proof with layout and output permutation up to ``formal_qubits`` used qubits, label ``checked-qcec``, NOT a proof: QCEC has a tolerance of about 1e-8;
    otherwise the numerical check, label ``checked-numeric``, up to ``max_verify_qubits``).  Only a verified candidate
    is returned; a candidate that is REFUTED is dropped; QCEC "not equivalent" with a passing numerical check is
    ``unverified``.  With ``require_proof`` only an exact ``proved-*`` label is accepted (this module produces none, so
    it always fails for hardware circuits); with ``require_qcec`` ``checked-qcec`` is accepted as well (the caller
    accepts the tolerance of QCEC).  If
    nothing is verified :class:`HwUnverified` is raised, or with ``allow_unverified`` the Qiskit reference is returned
    with ``verification == "unverified"``.
    Returns :class:`HwResult`; ``result.circuit`` is on the physical qubits of the device, the logical qubit i
    starts on ``init_map[i]`` and must be measured on ``final_map[i]``.
    """
    dev = backend if isinstance(backend, Device) else Device(backend)
    if mode not in ("fast", "deep"):
        raise ValueError("mode must be 'fast' or 'deep'")
    fast = mode == "fast"
    del WALL_HITS[:]
    work = FAST_ROUTE_WORK if (fast and seconds is None and trials is None) else None
    if seeds is None:
        seeds = tuple(range(FAST_SEEDS)) if fast else (0,)
    if seconds is None:
        seconds = 20.0
    use_fast_qopt = fast and qopt_seconds is None
    if qopt_seconds is None:
        qopt_seconds = FAST_QOPT_CAP if fast else 60.0   # fast: only an emergency cap, the work budget is FAST_QOPT_WORK
    if qc.num_clbits and any(_kind(i.operation) == "measure" for i in qc.data):
        qc = qc.remove_final_measurements(inplace=False)
    strategies = set(strategies or ("qiskit", "qopt+qiskit", "hw", "qopt+hw"))
    cands = []
    say = log or (lambda s: None)
    alts = [a.remove_final_measurements(inplace=False) if a.num_clbits else a for a in alternatives]
    if qopt and strategies & {"qopt+qiskit", "qopt+hw"}:
        t0 = time.time()
        try:
            l2, info = qopt_logical(qc, qopt_seconds, fast_sec=FAST_QOPT_WORK if use_fast_qopt else None)
            if use_fast_qopt and time.time() - t0 >= 0.98 * qopt_seconds:
                WALL_HITS.append("qopt")  # the emergency cap cut the search: not reproducible
            if info.get("replaced") and info.get("cx_after", 0) < info.get("cx_before", 0):
                alts.append(l2)
                say(f"qopt logical: CX {info.get('cx_before')} -> {info.get('cx_after')}, T {info.get('t_before')} -> "
                    f"{info.get('t_after')} ({time.time() - t0:.1f} s)")
            else:
                say(f"qopt logical: {info.get('skipped', 'no change')}")
        except Exception as e:  # never break a compilation because of the optional logical step
            say(f"qopt logical failed: {type(e).__name__}: {e}")
    if use_best and strategies & {"qopt+qiskit", "qopt+hw"}:
        t0 = time.time()
        b = best_logical(qc, qopt_seconds)
        if b is not None:
            alts.append(b)
            say(f"best logical (T1): 2q {sum(1 for i in qc.data if i.operation.num_qubits == 2)} -> "
                f"{sum(1 for i in b.data if i.operation.num_qubits == 2)} ({time.time() - t0:.1f} s)")
        else:
            say("best logical (T1): not available / no improvement")
    s0 = seeds[0] if seeds else 0
    lay = []
    if "qiskit" in strategies:
        for sd in seeds:
            c = qiskit_o3(qc, dev, sd)
            cands.append(c); lay.append(c.init_map)
    if "hw" in strategies:
        cands += route_hw(qc, dev, lay[:2], seconds, trials, seed=s0, objective=objective, log=log, work=work, rebuild=rebuild)
        qs = [c for c in cands if c.name == "qiskit"]
        if qs:  # Qiskit's best result moved to the best-calibrated isomorphic region (exact fidelity re-ranking)
            t1 = time.time()
            qb = min(qs, key=_key("fid"))
            c2, i2, f2 = relocate(qb.circuit, qb.init_map, qb.final_map, dev)
            if c2 is not qb.circuit:
                cands.append(Cand("qiskit+reloc", c2, i2, f2, analyze(c2, dev, f2), time.time() - t1,
                                  note=qb.note + " +relocate"))
    for k, alt in enumerate(alts):
        lay = []
        if alt.num_qubits != qc.num_qubits:
            say(f"alternative {k}: different number of qubits, skipped")
            continue
        if "qopt+qiskit" in strategies:
            for sd in seeds:
                c = qiskit_o3(alt, dev, sd, "qopt+qiskit")
                c.note += f" alt={k}"
                cands.append(c); lay.append(c.init_map)
        if "qopt+hw" in strategies:
            for c in route_hw(alt, dev, lay[:2], seconds, trials, seed=s0, name="qopt+hw", objective=objective, log=log,
                              work=work, rebuild=rebuild):
                c.note += f" alt={k}"
                cands.append(c)
    if not cands:
        raise ValueError("no candidate (empty strategy list?)")
    if rebuild:   # HW3: native rebuild of the two best candidates of every strategy (qoptct text optimizer on CZ/ECR/CX circuits)
        from .native import rebuild_native
        t_rb = time.time()
        by = {}
        for c in sorted(cands, key=_key(objective)):
            if not c.name.endswith("+blk"):
                by.setdefault(c.name, []).append(c)
        for nm, lst in by.items():
            for c in lst[:2]:
                new_c, rinfo = rebuild_native(c.circuit, dev, c.init_map, c.final_map, objective)
                if new_c is not None:
                    cands.append(Cand(nm + "+blk", new_c, c.init_map, c.final_map, analyze(new_c, dev, c.final_map),
                                      time.time() - t_rb, note=c.note + f" +native-blk({rinfo['text_status']})"))
        say(f"native rebuild: {time.time() - t_rb:.1f} s")
    key = _key(objective)
    best = {}
    for c in sorted(cands, key=key):
        best.setdefault(c.name, c)
    order = sorted(best.values(), key=key)
    refuted = []
    if not verify:
        win = order[0]
        win.verification = "unverified"
    else:
        win = None
        for c in order:  # best first; the first candidate that passes is returned (verify_all: check the others too)
            if win is not None and not verify_all:
                break
            if not valid_for(c.circuit, dev):
                c.verified, c.verification = False, "refuted"
            else:
                c.verified, c.verification = verify_formal(qc, c.circuit, c.init_map, c.final_map,
                                                           max_qubits=formal_qubits, max_numeric_qubits=max_verify_qubits,
                                                           rigorous=rigorous)
            if c.verified is False:
                refuted.append(c.name)
                say(f"candidate {c.name} REFUTED / invalid for the device: dropped")
            elif c.verified is True and win is None and (not (require_proof or require_qcec) or is_proof(c.verification) or (require_qcec and c.verification == 'checked-qcec')):
                win = c
        if win is None:
            if not allow_unverified:
                raise HwUnverified("no candidate could be verified (" + ("proof required; " if require_proof else "QCEC check required; " if require_qcec else "")
                                   + f"used qubits above the checker limit?); refuted: {refuted or 'none'}")
            win = next((c for c in order if c.name == "qiskit" and c.verified is not False), None) or order[0]
            win.verification = "unverified"
    reproducible = fast and work is not None and not WALL_HITS
    return HwResult(win.circuit, win.init_map, win.final_map, win.metrics, win.name, win.verified, cands, best, qc,
                    verification=win.verification, reproducible=reproducible, mode=mode, refuted=refuted)
