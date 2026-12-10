# SPDX-License-Identifier: Apache-2.0
"""Two-qubit block resynthesis (R6): `qoptct rot optimize --blocks`.

Stage A is the proved rot optimizer (qoptct.rot.cli.optimize_text, exact proof against the input).  Stage B (this module)
works on the TEXT stage A wrote, as the standard reader (Qiskit) reads it:
  1. collect blocks: maximal sets of gates acting on one qubit pair (1-qubit gates in front of / behind are absorbed),
  2. synthesise every block with the KAK-based TwoQubitBasisDecomposer (<= 3 CX), clean the 1-qubit angles
     (multiples of pi/4 written as named gates), keep the candidate only if it has strictly fewer CX,
  3. write the circuit, read the written text back and CERTIFY it with qoptct.rot.blockcert (independent of steps 1-2):
     unchanged gates identical, each block distance bounded with interval arithmetic.
The label of a changed result is PROVED-WITHIN-EPS with the number (sum of block bounds + the reader discrepancy of stage A);
without a strict bound nothing is replaced and the stage-A result stands.  Synthesis, collection and writer are not trusted.
"""
import math

from .blockcert import CertError, GATES_1Q, GATES_2Q, block_bound, certify, gate_list

__all__ = ['optimize_blocks_text', 'collect_blocks']

COST = {'cx': 1, 'cz': 1, 'swap': 3}
ROUNDS = 3                # block passes (each one certified against the text before it; bounds add up)
TOL_BLOCK = 1e-12          # per block: larger bound -> block not replaced
SNAP = 5e-14


def input_confirmed(rep):
    """True when the report of `fold_text` / `optimize_text` says that the standard reader (Qiskit) and our reader agree on
    the INPUT (rot.stdcheck); only then may a certified stage start from Qiskit's reading of the input text."""
    sr = rep.get('standard_reader') or {}
    return (sr.get('input') or {}).get('agree') is True


def input_discrepancy(rep):
    """Upper bound (float) of the reading difference our reader / Qiskit on the input (0 when exact or not reported)."""
    from .epsilon import upper_float
    d = ((rep.get('standard_reader') or {}).get('input') or {}).get('discrepancy')
    return upper_float(d) if d else 0.0


def read_text(text):
    from qiskit import qasm2, qasm3
    if text.lstrip().startswith('OPENQASM 2'):
        return qasm2.loads(text, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)
    from ..stdgate import loads3
    return loads3(text)


def collect_blocks(gl):
    """gate list -> [(members, qubits)] blocks containing at least one 2-qubit gate."""
    open_, blocks, pend = {}, {}, {}

    def close(q):
        bid = open_.pop(q, None)
        if bid is not None:
            for o in blocks[bid]['qs']:
                if open_.get(o) == bid:
                    del open_[o]

    for i, (name, w, cl, prm, cond) in enumerate(gl):
        plain = not cl and not cond
        if plain and name in GATES_1Q and len(w) == 1:
            q = w[0]
            if q in open_:
                blocks[open_[q]]['mem'].append(i)
            else:
                pend.setdefault(q, []).append(i)
        elif plain and name in GATES_2Q and len(w) == 2 and w[0] != w[1]:
            a, b = w
            if a in open_ and open_.get(a) == open_.get(b):
                blocks[open_[a]]['mem'].append(i)
                blocks[open_[a]]['n2'] += 1
            else:
                close(a)
                close(b)
                bid = len(blocks)
                blocks[bid] = dict(mem=sorted(pend.pop(a, []) + pend.pop(b, []) + [i]), qs=tuple(sorted((a, b))), n2=1)
                open_[a] = open_[b] = bid
        else:
            for q in w:
                close(q)
                pend.pop(q, None)
    return [(b['mem'], b['qs']) for b in blocks.values() if b['n2'] >= 1]


def _clean(gates):
    """gates [(name, wire, params)] from the decomposer (rz, ry, cx) -> cleaned list: tiny angles dropped, multiples of
    pi/4 as named gates.  (Only global phases are changed; the certificate checks the rest.)"""
    out = []
    for name, ws, prm in gates:
        if name == 'rz':
            th = math.remainder(prm[0], 2 * math.pi)
            if abs(th) < SNAP:
                continue
            k = th / (math.pi / 4)
            if abs(k - round(k)) * (math.pi / 4) < SNAP:
                k = int(round(k)) % 8
                for nm in {1: ['t'], 2: ['s'], 3: ['s', 't'], 4: ['z'], 5: ['z', 't'], 6: ['sdg'], 7: ['tdg']}[k]:
                    out.append((nm, ws, ()))
                continue
            out.append(('rz', ws, (th,)))
        elif name == 'ry':
            th = math.remainder(prm[0], 2 * math.pi)
            if abs(th) < SNAP:
                continue
            if abs(abs(th) - math.pi) < SNAP:
                out.append(('y', ws, ()))
                continue
            out.append(('ry', ws, (th,)))
        else:
            out.append((name, ws, tuple(prm)))
    return out


def synth_block(ops, mem, qs, gl):
    """-> (new gate list [(name, wires, params)], cx_new, cx_old) or None."""
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import CXGate
    from qiskit.quantum_info import Operator
    from qiskit.synthesis import TwoQubitBasisDecomposer
    cx_old = sum(COST[gl[i][0]] for i in mem if gl[i][0] in COST)
    if cx_old < 2:
        return None
    a, b = qs
    loc = QuantumCircuit(2)
    for i in mem:
        w = gl[i][1]
        loc.append(ops[i], [0 if x == a else 1 for x in w])
    dec = TwoQubitBasisDecomposer(CXGate(), euler_basis='ZYZ')
    try:
        sub = dec(Operator(loc).data, approximate=False)
    except Exception:
        return None
    gates = []
    for ins in sub.data:
        from .qasm import std_name
        nm = std_name(ins.operation)
        w = tuple((a, b)[sub.find_bit(q).index] for q in ins.qubits)
        if nm not in ('rz', 'ry', 'cx'):
            return None
        gates.append((nm, w, tuple(float(p) for p in ins.operation.params)))
    new = _clean(gates)
    cx_new = sum(1 for g in new if g[0] == 'cx')
    if cx_new >= cx_old:
        return None
    return new, cx_new, cx_old


def _mk(name, prm):
    from qiskit.circuit.library import standard_gates as sg
    t = dict(rz=sg.RZGate, ry=sg.RYGate, cx=sg.CXGate, t=sg.TGate, s=sg.SGate, sdg=sg.SdgGate, tdg=sg.TdgGate,
             z=sg.ZGate, y=sg.YGate)
    return t[name](*prm)


def blocks_pass(qc, tol_block=TOL_BLOCK, objective='cx'):
    """-> (new QuantumCircuit or None, plan, info).  plan = [(members, new_len)] for `certify`."""
    gl = gate_list(qc)
    ops = [ins.operation for ins in qc.data]
    qubits = [ins.qubits for ins in qc.data]
    plan, repl = [], {}
    info = dict(blocks=0, replaced=0, cx_before=0, cx_after=0)
    for mem, qs in collect_blocks(gl):
        info['blocks'] += 1
        r = synth_block(ops, mem, qs, gl)
        if r is None:
            continue
        new, cx_new, cx_old = r
        if objective != 'cx':                    # D1: depth-aware acceptance (CX is strictly smaller already)
            from .depth import gate_depth
            d_old = gate_depth([(gl[i][0], gl[i][1]) for i in mem])
            d_new = gate_depth(new)
            if (objective == 'depth' and d_new > d_old) or (objective == 'balanced' and d_new - d_old > cx_old - cx_new):
                info['rejected_depth'] = info.get('rejected_depth', 0) + 1
                continue
        try:
            bnd = block_bound([(gl[i][0], gl[i][1], gl[i][3]) for i in mem], new, qs)
        except CertError:
            continue
        if bnd > tol_block:
            info['rejected_bound'] = info.get('rejected_bound', 0) + 1
            continue
        plan.append((mem, len(new)))
        repl[mem[-1]] = (mem, new)
        info['replaced'] += 1
        info['cx_before'] += cx_old
        info['cx_after'] += cx_new
    if not plan:
        return None, plan, info
    skip = {i for mem, _ in plan for i in mem}
    out = qc.copy_empty_like()
    for i, ins in enumerate(qc.data):
        if i in repl:
            for nm, w, prm in repl[i][1]:
                out.append(_mk(nm, prm), [qc.qubits[x] for x in w])
        elif i not in skip:
            out.append(ins)
    return out, plan, info


def optimize_blocks_text(text, version_out=None, budget=60.0, eps='1e-9', cx=True, seed_fallback=True, objective='cx'):
    """Stage A (proved rot optimize) then stage B (blocks, certified).  -> (out_text or None, report).
    out_text None: stage A failed to prove AND stage B changed nothing (caller writes the input)."""
    from fractions import Fraction
    from .cli import optimize_text
    from .epsilon import to_fraction
    from .rigorous import fmt_up as fu
    mid_text, rep = optimize_text(text, version_out, budget, False, cx=cx, objective=objective, layout=False, guard=False)

    def stand():
        # stage A stands: written again with the depth layout (proved directly by the prover; the blocks stage must see the
        # plain layout, otherwise exchanging commuting gates changes which gates form a block and CX can get worse)
        if mid_text is None:
            return mid_text, rep
        t2, r2 = optimize_text(text, version_out, budget, False, cx=cx, objective=objective, layout=True)
        if t2 is None or r2['after']['cx_total'] != rep['after']['cx_total']:
            return mid_text, rep
        r2['blocks_stage'] = rep['blocks_stage']
        return t2, r2
    rep['blocks_stage'] = dict(ran=False)
    if mid_text is None and not input_confirmed(rep):
        # T1 (HOLES T1-H1): the certificate speaks about the STANDARD reader's reading.  When that reading of the input is
        # not confirmed by ours (e.g. a custom `gate sxdg a { h a; }` that Qiskit reads as its library SXdgGate), the
        # certified text would be equal to Qiskit's reading, not to the file: nothing is replaced.
        rep['blocks_stage'] = dict(ran=False, why='the standard reading of the input is not confirmed')
        return stand()
    base_text = mid_text if mid_text is not None else text
    try:
        qc = read_text(base_text)
        out, plan, info = blocks_pass(qc, objective=objective)
    except CertError as e:
        rep['blocks_stage'] = dict(ran=False, why=str(e))
        return stand()
    except Exception as e:                       # reader or synthesiser problem: stage A result stands
        rep['blocks_stage'] = dict(ran=False, why='%s: %s' % (type(e).__name__, str(e)[:200]))
        return stand()
    from qiskit import qasm2, qasm3
    ver3 = not base_text.lstrip().startswith('OPENQASM 2')
    total = Fraction(0)
    rounds, tot_info = 0, dict(blocks=info['blocks'], replaced=0, cx_before=0, cx_after=0)
    if 'rejected_bound' in info:
        tot_info['rejected_bound'] = info['rejected_bound']
    out_text = None
    cur_qc, cur_out, cur_plan, cur_info = qc, out, plan, info
    try:
        while cur_out is not None:
            txt = (qasm3 if ver3 else qasm2).dumps(cur_out)
            qn = read_text(txt)                    # the certificate runs on the text as the standard reader sees it
            cert = certify(gate_list(cur_qc), gate_list(qn), cur_plan, cur_qc.num_qubits, qn.num_qubits)
            total += cert['total']
            out_text = txt
            rounds += 1
            for k in ('replaced', 'cx_before', 'cx_after'):
                tot_info[k] += cur_info[k]
            if rounds >= ROUNDS:
                break
            cur_qc = qn
            cur_out, cur_plan, cur_info = blocks_pass(cur_qc, objective=objective)
    except Exception as e:
        rep['blocks_stage'] = dict(ran=True, certified=False, why='%s: %s' % (type(e).__name__, str(e)[:300]), **info)
        return stand()
    rep['blocks_stage'] = dict(ran=True, rounds=rounds, **tot_info)
    if out_text is None:                          # nothing replaced: the stage-A result (and its label) stands
        return stand()
    disc = rep.get('reader_discrepancy')
    if mid_text is not None:
        total += Fraction(disc) if disc is not None else Fraction(0)
    else:                                         # T1: started from the input text: our / Qiskit reading difference counts
        total += Fraction(input_discrepancy(rep))
    limit = to_fraction(eps)
    bs = rep['blocks_stage']
    bs.update(certified=True, total_upper=fu(total), eps=eps)
    if total > limit:
        bs.update(certified=False, why='bound %s exceeds eps %s' % (fu(total), eps))
        return stand()
    try:                                          # D1: commutation scheduling of the certified text (independent permutation check)
        from .depth import schedule_text
        st, sinfo = schedule_text(out_text, ver3)
        bs['schedule'] = sinfo
        if st is not None:
            out_text = st
    except Exception as e:
        bs['schedule'] = dict(why='%s: %s' % (type(e).__name__, str(e)[:200]))
    rep.update(status='PROVED-WITHIN-EPS', verification='proved-within-eps', bound_upper=fu(total),
               stage=str(rep.get('stage')) + '+blocks', up_to_global_phase=True)
    return out_text, rep
