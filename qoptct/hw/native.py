"""Rebuild of a compiled circuit on the NATIVE gates of the chip (HW3).

After layout, routing and translation the circuit consists of CZ / ECR / CX plus rz, sx, x on physical qubits.  This module
runs qoptct's own text optimizer on it:

  1. the used physical qubits are compacted and the circuit is rewritten *exactly* (up to a global phase) into
     {cx, cz, rz, sx, x} (ECR is expanded by Qiskit's equivalence library),
  2. ``qoptct.rot.blocks.optimize_blocks_text``: stage A (commutation-aware cancellation / folding, proved exactly against the
     text) and stage B (two-qubit block resynthesis, every block bounded by interval arithmetic in ``blockcert``),
     with the depth objectives of D1/D2 (``cx`` / ``depth`` / ``balanced``) and the D2 input guard.  The status of this step is
     ``PROVED`` / ``PROVED-WITHIN-EPS`` against the *text* of step 1,
  3. the result is brought back to the native gates of the chip (block consolidation + exact two-qubit synthesis +
     translation + Qiskit's level-3 loop, ``compiler.finish``) and accepted only if every gate is supported by the device on
     the qubits it acts on and the result is better for the objective.

Nothing here is trusted: steps 1 and 3 are Qiskit rewrites, so the final circuit is always checked end to end against the
LOGICAL circuit by :func:`qoptct.hw.formal.verify_formal` (label ``proved-within-eps`` / ``checked-qcec`` / ``checked-numeric``).
The routing is not changed: the optimizer only removes / merges / resynthesizes gates on the pairs that are already coupled; a
result that uses an uncoupled pair is dropped.
"""
import time

from qiskit import QuantumCircuit, qasm2, transpile

from ..rot.qasm import _special_kind as _kind
from .check import _compact
from .metrics import analyze

ROT_OBJECTIVE = {"fid": "cx", "twoq": "cx", "depth": "depth", "balanced": "balanced"}
TEXT_BASIS = ["cx", "cz", "rz", "sx", "x"]


def _note_wall(elapsed, budget, what):
    """The text optimizer works with a wall-clock budget per proof; a call that used (nearly) all of it may have been cut short, so the
    run is no longer guaranteed to be reproducible: recorded in compiler.WALL_HITS (-> HwResult.reproducible False)."""
    if elapsed >= 0.98 * budget:
        from .compiler import WALL_HITS
        WALL_HITS.append(what)


def _compact_circuit(circ, init_map, final_map):
    order, idx = _compact(circ, list(init_map), list(final_map))
    k = len(order)
    c = QuantumCircuit(k, global_phase=circ.global_phase)
    for ins in circ.data:
        if _kind(ins.operation) in ("barrier", "delay"):
            continue
        c.append(ins.operation, [idx[circ.find_bit(q).index] for q in ins.qubits])
    return c, order


def to_text(compact):
    """Exact OpenQASM 2 text of a compact native circuit, in gates the rot optimizer reads."""
    tc = transpile(compact, basis_gates=TEXT_BASIS, optimization_level=0)
    return qasm2.dumps(tc)


def from_text(text, order, n_phys):
    """Circuit on ``n_phys`` physical qubits (compact qubit i -> ``order[i]``) from an OpenQASM 2 text."""
    from ..rot.blocks import read_text
    qn = read_text(text)
    out = QuantumCircuit(n_phys, global_phase=qn.global_phase)
    for ins in qn.data:
        if _kind(ins.operation) in ("barrier", "delay"):
            continue
        out.append(ins.operation, [order[qn.find_bit(q).index] for q in ins.qubits])
    return out


def _better(m_new, m_old, objective):
    if objective == "twoq":
        return (m_new["twoq"], m_new["depth2q"], -m_new["fid"]) < (m_old["twoq"], m_old["depth2q"], -m_old["fid"])
    if objective == "depth":
        return (m_new["depth2q"], m_new["twoq"], -m_new["fid"]) < (m_old["depth2q"], m_old["twoq"], -m_old["fid"])
    if objective == "balanced":
        return (m_new["twoq"] + m_new["depth2q"], -m_new["fid"]) < (m_old["twoq"] + m_old["depth2q"], -m_old["fid"])
    return (-m_new["fid"], m_new["twoq"]) < (-m_old["fid"], m_old["twoq"])


def rebuild_native(circ, dev, init_map, final_map, objective="fid", budget=20.0, eps="1e-9", rounds=2, log=None):
    """-> (circuit or None, info).  ``circuit`` (physical qubits of ``dev``) is returned only when it is valid for the device and
    better than ``circ`` for ``objective``; the qubit maps do not change.  ``info`` always holds ``status`` (what happened),
    ``text_status`` / ``text_bound`` (certificate of the text step) and ``seconds``."""
    from .compiler import finish, valid_for
    from ..rot.blocks import optimize_blocks_text
    t0 = time.time()
    info = {"rounds": 0, "status": "no-change"}
    cur = circ
    cur_m = analyze(circ, dev, final_map)
    bound_total = 0.0
    statuses = []
    changed = False
    for r in range(rounds):
        try:
            comp, order = _compact_circuit(cur, init_map, final_map)
            if comp.num_nonlocal_gates() == 0:
                break
            text = to_text(comp)
            t_rot = time.time()
            out_text, rep = optimize_blocks_text(text, None, budget, eps, cx=True, objective=ROT_OBJECTIVE[objective])
            _note_wall(time.time() - t_rot, budget, "native")
        except Exception as e:  # never break a compilation because of the optional rebuild
            info["status"] = "error: %s: %s" % (type(e).__name__, str(e)[:160])
            break
        if out_text is None or out_text == text:
            info["status"] = "no-change"
            break
        try:
            new = from_text(out_text, order, dev.n)
            new = finish(new, dev)
        except Exception as e:
            info["status"] = "back-translation failed: %s: %s" % (type(e).__name__, str(e)[:160])
            break
        if not valid_for(new, dev):
            info["status"] = "invalid-for-device"
            break
        m = analyze(new, dev, final_map)
        info["rounds"] = r + 1
        statuses.append(rep.get("status"))
        if rep.get("bound_upper") is not None:
            try:
                bound_total += float(rep["bound_upper"])
            except (TypeError, ValueError):
                pass
        if not _better(m, cur_m, objective):
            info["status"] = "not-better"
            break
        cur, cur_m, changed = new, m, True
        info["status"] = "improved"
        if log:
            log(f"native rebuild round {r + 1}: 2q {m['twoq']} depth2q {m['depth2q']} fid {m['fid']:.4f}")
    info.update(text_status=statuses, text_bound=bound_total, seconds=round(time.time() - t0, 2),
                budget_hit=(time.time() - t0) >= 0.98 * budget * max(1, rounds))
    return (cur if changed else None), info


def rebuild_routed(raw, dev, init_map, final_map, objective="fid", budget=20.0, eps="1e-9"):
    """Same text optimizer on the ROUTED circuit before it is translated to native gates (it still holds the SWAPs of the router and
    the logical gates, so cancellations across a SWAP and merged blocks are visible).  -> (circuit or None, info); ``None`` when
    nothing changed.  The result still has to be finished (``compiler.finish``); the qubit maps are unchanged."""
    from ..rot.blocks import optimize_blocks_text
    t0 = time.time()
    info = {"status": "no-change"}
    try:
        comp, order = _compact_circuit(raw, init_map, final_map)
        if comp.num_nonlocal_gates() == 0:
            return None, info
        tc = transpile(comp, basis_gates=TEXT_BASIS + ["swap"], optimization_level=0)
        text = qasm2.dumps(tc)
        t_rot = time.time()
        out_text, rep = optimize_blocks_text(text, None, budget, eps, cx=True, objective=ROT_OBJECTIVE[objective])
        _note_wall(time.time() - t_rot, budget, "routed-rebuild")
        if out_text is None or out_text == text:
            return None, info
        new = from_text(out_text, order, raw.num_qubits)
        info.update(status="rebuilt", text_status=rep.get("status"), text_bound=rep.get("bound_upper"))
        return new, info
    except Exception as e:
        info["status"] = "error: %s: %s" % (type(e).__name__, str(e)[:160])
        return None, info
    finally:
        info["seconds"] = round(time.time() - t0, 2)
