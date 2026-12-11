# SPDX-License-Identifier: Apache-2.0
"""T1: `qoptct rot optimize --best` -- the proved optimizer, then certified block rewrites repeated to a fixed point.

Pipeline (every step is proved or certified against the text before it; the bounds add up by the triangle inequality):
  D  = `rot optimize` (exact proof against the input; the dev result),
  repeat (at most ROUNDS_BEST times, while the CX count goes down):
      B  = 2-qubit blocks re-synthesised (R6 `blocks_pass`, certified by `blockcert.certify` on the written text),
      O  = `rot optimize` of B (exact proof against B; kept only if it has no more CX than B),
  M  = runs of >= 2 single-qubit gates on one wire merged into ONE `u` gate (1-qubit blocks, the same certificate),
  S  = commutation scheduling (`depth.schedule_text`, independent permutation check).
The result is returned only if it is better than D by (CX, depth) in the one counting basis (`depth.count_text`);
otherwise D (exact) is returned.  Label: PROVED-WITHIN-EPS with the sum of all block bounds and reader discrepancies
(<= eps), or the label of D.  Nothing new is trusted: the synthesisers, collectors and writers are checked by the
certificate / prover after the fact.
"""
from fractions import Fraction

from .blockcert import CertError, GATES_1Q, certify, gate_list

__all__ = ['optimize_best_text', 'merge1q_pass']

ROUNDS_BEST = 4            # outer rounds blocks -> re-optimize
REOPT_GATES = 6000         # re-optimize only circuits with at most this many gates (structural, reproducible)
TOL_1Q = 1e-12             # per merged run: larger bound -> run not merged


def _u_params(mat):
    """2x2 unitary -> (theta, phi, lam) of U(theta, phi, lam) equal up to a global phase, or None for (near) identity."""
    from qiskit.synthesis import OneQubitEulerDecomposer
    import numpy as np
    m = np.asarray(mat, dtype=complex)
    d = OneQubitEulerDecomposer('U3')
    th, ph, la = (float(x) for x in d.angles(m))
    return th, ph, la


def merge1q_pass(qc, tol=TOL_1Q):
    """-> (new QuantumCircuit or None, plan, info).  Maximal runs (>= 2 gates) of plain single-qubit gates on one wire,
    with nothing else on that wire in between, become one `u` gate (or nothing, if the run is the identity up to phase)."""
    import numpy as np
    from qiskit.circuit.library import UGate
    from qiskit.quantum_info import Operator
    from .blockcert import block_bound
    gl = gate_list(qc)
    runs, cur = [], {}
    for i, (name, w, cl, prm, cond) in enumerate(gl):
        if len(w) == 1 and not cl and not cond and name in GATES_1Q:
            cur.setdefault(w[0], []).append(i)
            continue
        for q in w:
            r = cur.pop(q, None)
            if r and len(r) >= 2:
                runs.append(r)
        if not w:                       # e.g. a global-phase instruction: no wires, closes nothing
            continue
    runs += [r for r in cur.values() if len(r) >= 2]
    plan, repl = [], {}
    info = dict(runs=len(runs), merged=0, gates_before=0, gates_after=0, rejected_bound=0)
    for mem in sorted(runs):
        m = np.eye(2, dtype=complex)
        for i in mem:
            m = Operator(qc.data[i].operation).data @ m
        th, ph, la = _u_params(m)
        new = [] if (abs(abs(np.trace(m)) - 2) < 1e-15) else [('u', (gl[mem[0]][1][0],), (th, ph, la))]
        try:
            bnd = block_bound([(gl[i][0], gl[i][1], gl[i][3]) for i in mem], new, gl[mem[0]][1])
        except CertError:
            continue
        if bnd > tol:
            info['rejected_bound'] += 1
            continue
        plan.append((mem, len(new)))
        repl[mem[-1]] = new
        info['merged'] += 1
        info['gates_before'] += len(mem)
        info['gates_after'] += len(new)
    if not plan:
        return None, plan, info
    skip = {i for mem, _ in plan for i in mem}
    out = qc.copy_empty_like()
    for i, ins in enumerate(qc.data):
        if i in repl:
            for _, w, prm in repl[i]:
                out.append(UGate(*prm), [qc.qubits[w[0]]])
        elif i not in skip:
            out.append(ins)
    return out, plan, info


def cz2cx_pass(qc):
    """-> (new QuantumCircuit or None, plan, info).  Every plain cz becomes h(t) cx(c, t) h(t) (each cz a 2-qubit block of
    the certificate), so that the h can be merged into the neighbouring single-qubit gates (merge1q_pass)."""
    from qiskit.circuit.library import CXGate, HGate
    gl = gate_list(qc)
    plan, repl = [], {}
    for i, (name, w, cl, prm, cond) in enumerate(gl):
        if name == 'cz' and len(w) == 2 and not cl and not cond and w[0] != w[1]:
            plan.append(([i], 3))
            repl[i] = w
    if not plan:
        return None, plan, dict(cz=0)
    out = qc.copy_empty_like()
    for i, ins in enumerate(qc.data):
        if i in repl:
            c, t = (qc.qubits[x] for x in repl[i])
            out.append(HGate(), [t])
            out.append(CXGate(), [c, t])
            out.append(HGate(), [t])
        else:
            out.append(ins)
    return out, plan, dict(cz=len(plan))


def _certified_step(text, step, cert=certify):
    """step(qc) -> (new qc or None, plan, info).  -> (new_text or None, bound Fraction, info).  The certificate (`cert`:
    blockcert.certify, or cert3.certify3 for blocks on three wires) runs on the written text as the standard reader
    reads it."""
    from qiskit import qasm2, qasm3
    from .blocks import read_text
    ver3 = not text.lstrip().startswith('OPENQASM 2')
    qc = read_text(text)
    out, plan, info = step(qc)
    if out is None:
        return None, Fraction(0), info
    txt = (qasm3 if ver3 else qasm2).dumps(out)
    qn = read_text(txt)
    a, b = gate_list(qc), gate_list(qn)
    plan = plan + _rounding_blocks(a, b, plan)
    res = cert(a, b, plan, qc.num_qubits, qn.num_qubits)
    return txt, res['total'], info


def _rounding_blocks(a, b, plan):
    """Qiskit's writer may print an UNCHANGED gate with a different double (it snaps `33*pi/32 - 1.570796326794897` to
    `17*pi/32`: 1 ulp apart).  Such a gate (same name, wires, bits; other parameters) is added to the plan as a block of
    its own, so the certificate bounds the difference rigorously instead of refusing the whole step.  Nothing is trusted:
    `certify` checks the structure and computes the bound."""
    from .blockcert import GATES_2Q
    is_mem = {}
    for k, (mem, nl) in enumerate(plan):
        for i in mem:
            is_mem[i] = k
    extra, j = [], 0
    for i, g in enumerate(a):
        k = is_mem.get(i)
        if k is None:
            if j < len(b) and b[j] != g and b[j][:3] == g[:3] and b[j][4] == g[4] and not g[2] and not g[4] \
                    and (g[0] in GATES_1Q or g[0] in GATES_2Q):
                extra.append(([i], 1))
            j += 1
        elif i == plan[k][0][-1]:
            j += plan[k][1]
    return extra


def _blocks_step(objective):
    from .blocks import blocks_pass

    def f(qc):
        return blocks_pass(qc, objective=objective)
    return f


def _ngates(text):
    return sum(1 for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith(('OPENQASM', 'include', 'qreg', 'creg', 'qubit', 'bit', '//', 'gate', '}')))


def _disc(rep):
    d = rep.get('reader_discrepancy')
    return Fraction(d) if d is not None else Fraction(0)


def _blocks3_step(objective, work):
    from .blocks3 import blocks3_pass

    def f(qc):
        return blocks3_pass(qc, objective=objective, work=work)
    return f


ROUNDS_3Q = 2              # L8: rounds of 3-wire blocks (each followed by the 2-qubit rounds)
WORK_3Q = 1500             # L8: numeric fits per 3-wire round (structural limit, reproducible)


def _improve(base, total, budget, cx, objective, merge1q, rounds, reopt_gates, blocks3=0):
    """Certified rewrites of the (proved) text `base`.  -> (text, total bound Fraction, info).  Raises on any failure.
    blocks3 > 0 (L8): after the 2-qubit rounds, blocks on three wires are re-synthesised (blocks3.blocks3_pass, certified
    by cert3.certify3 on the written text) with that work limit; after a successful 3-wire round the 2-qubit rounds run
    again."""
    from .cli import optimize_text
    from .depth import count_text, schedule_text
    from .rigorous import fmt_up as fu
    info = dict(rounds=[], merge1q=None, schedule=None, blocks=dict(blocks=0, replaced=0, cx_before=0, cx_after=0))
    blk = info['blocks']
    cur = base
    cur_cx = count_text(base)[0]

    def rounds2(cur, cur_cx, total):
        for r in range(rounds):
            b_text, b_bound, b_info = _certified_step(cur, _blocks_step(objective))
            step = dict(round=r + 1, blocks=b_info)
            info['rounds'].append(step)
            if b_text is None:
                break
            for k in blk:
                blk[k] += b_info.get(k, 0)
            total += b_bound
            cur = b_text
            step['bound'] = fu(b_bound)
            if reopt_gates and _ngates(cur) <= reopt_gates:
                o_text, o_rep = optimize_text(cur, None, budget, False, cx=cx, objective=objective, layout=False, guard=False)
                step['reopt'] = o_rep.get('status')
                if o_text is not None:
                    o_cx, b_cx = count_text(o_text)[0], count_text(cur)[0]
                    step['reopt_cx'] = (b_cx, o_cx)
                    if o_cx <= b_cx:
                        total += _disc(o_rep)
                        cur = o_text
            new_cx = count_text(cur)[0]
            step['cx'] = new_cx
            if new_cx >= cur_cx:
                break
            cur_cx = new_cx
        return cur, min(cur_cx, count_text(cur)[0]), total

    cur, cur_cx, total = rounds2(cur, cur_cx, total)
    for _ in range(ROUNDS_3Q if blocks3 else 0):
        from .cert3 import certify3
        t_text, t_bound, t_info = _certified_step(cur, _blocks3_step(objective, blocks3), cert=certify3)
        info.setdefault('blocks3', []).append(dict(t_info, bound=fu(t_bound)))
        if t_text is None:
            break
        t_cx = count_text(t_text)[0]
        if t_cx >= cur_cx:
            break
        total += t_bound
        cur, cur_cx = t_text, t_cx
        for k in ('replaced', 'cx_before', 'cx_after'):
            blk[k] += t_info.get(k, 0)
        cur, cur_cx, total = rounds2(cur, cur_cx, total)
    if merge1q:
        z_text, z_bound, z_info = _certified_step(cur, cz2cx_pass)
        m_text, m_bound, m_info = _certified_step(z_text if z_text is not None else cur, merge1q_pass)
        info['merge1q'] = m_info
        if m_text is not None:
            total += z_bound + m_bound
            cur = m_text
            info['merge1q'].update(bound=fu(m_bound), cz=z_info.get('cz', 0))
    if cur is not base:
        try:
            st, sinfo = schedule_text(cur, not cur.lstrip().startswith('OPENQASM 2'))
            info['schedule'] = sinfo
            if st is not None:
                cur = st
        except Exception as e:
            info['schedule'] = dict(why='%s: %s' % (type(e).__name__, str(e)[:200]))
    return cur, total, info


PAULI_GATES = 4000          # the Pauli-resynthesis base only for inputs with at most this many gates (structural)
PAULI_WORK = 4000           # rot pauli --fast work budget (resynthesised rotations; reproducible)


def _pick(cands, trade_depth=False):
    """cands: [(cx, depth, tag, ...)].  Default (L8): the fewest CX, then the least depth -- so the result never has more
    CX than any candidate (the dev result and the `--blocks` result are candidates).  trade_depth=True (the T1 rule,
    flag --trade-depth): a candidate with fewer CX but more depth than another one is taken only if the CX saved >= the
    depth added (the D1 `balanced` rule), i.e. CX may be given up for depth."""
    best = min(cands, key=lambda c: (c[0], c[1]))
    if not trade_depth:
        return best
    for c in sorted(cands, key=lambda c: (c[1], c[0])):
        if c is best:
            break
        if best[1] - c[1] > c[0] - best[0]:     # depth added by `best` exceeds the CX it saves
            best = c
            break
    return best


def optimize_best_text(text, version_out=None, budget=60.0, eps='1e-9', cx=True, objective='cx', merge1q=True,
                       rounds=ROUNDS_BEST, reopt_gates=REOPT_GATES, pauli=True, trade_depth=False, blocks3=WORK_3Q,
                       blocks_base=True):
    """-> (out_text or None, report).  None only when the plain optimizer could not prove anything AND no certified
    rewrite applied (the caller writes the input).  Bases: the `rot optimize` result (dev) and, for inputs with at most
    PAULI_GATES gates, the `rot pauli --fast` result (exact Pauli-frame proof); each is improved by `_improve`; the
    final choice is made by `_pick` and must be better than the dev result by (CX, depth), else the dev result."""
    from .cli import objective_key, optimize_text, pauli_text
    from .depth import count_text
    from .epsilon import to_fraction
    from .rigorous import fmt_up as fu
    if blocks3:
        from . import blocks3 as _b3
        _b3._CACHE.clear()               # one call = one reproducible result, whatever ran before in this process
    d_text, rep = optimize_text(text, version_out, budget, False, cx=cx, objective=objective)
    info = dict(candidates={})
    rep['best_stage'] = info
    if d_text is None and version_out is not None:
        info['why'] = 'plain optimizer not proved and another output version asked: input written'
        return d_text, rep
    from .blocks import input_confirmed, input_discrepancy
    if d_text is None and not input_confirmed(rep):
        # HOLES T1-H1: certified stages speak about Qiskit's reading; without a confirmed reading of the input they could
        # certify Qiskit's meaning of a file whose own meaning differs (custom `gate sxdg a { h a; }`)
        info['why'] = 'the standard reading of the input is not confirmed: no certified stage'
        return d_text, rep
    base = d_text if d_text is not None else text
    try:
        cx_d, dep_d = count_text(base)
    except Exception as e:
        info['why'] = 'count failed: %s' % type(e).__name__
        return d_text, rep
    info['dev'] = (cx_d, dep_d)
    limit = to_fraction(eps)
    bases = [('opt', base, _disc(rep) if d_text is not None else Fraction(input_discrepancy(rep)), rep)]
    if pauli and _ngates(text) <= PAULI_GATES:
        try:
            p_text, p_rep = pauli_text(text, version_out, budget, False, fast=dict(work=PAULI_WORK), objective=objective)
            info['pauli'] = dict(stage=p_rep.get('stage'), status=p_rep.get('status'))
            if p_text is not None and p_rep.get('stage') == 'pauli' and p_rep.get('status') == 'PROVED':
                bases.append(('pauli', p_text, _disc(p_rep), p_rep))
        except Exception as e:
            info['pauli'] = dict(why='%s: %s' % (type(e).__name__, str(e)[:200]))
    if blocks_base and version_out is None:
        # L8: the `rot optimize --blocks` result (stage A written without the depth layout, then blocks) as one more
        # base, so that --best never has more CX than --blocks.  Its own certified bound is the starting total.
        try:
            from .blocks import optimize_blocks_text
            k_text, k_rep = optimize_blocks_text(text, version_out, budget, eps, cx=cx, objective=objective)
            info['blocks_base'] = dict(status=k_rep.get('status'), stage=k_rep.get('stage'))
            if k_text is not None:
                info['blocks_base']['result'] = count_text(k_text)
            if k_text is not None and k_rep.get('status') == 'PROVED-WITHIN-EPS' and k_rep.get('bound_upper'):
                bases.append(('blk', k_text, Fraction(str(k_rep['bound_upper'])), k_rep))
        except Exception as e:
            info['blocks_base'] = dict(why='%s: %s' % (type(e).__name__, str(e)[:200]))
    cands = [(cx_d, dep_d, 'dev', d_text, Fraction(0), None)]
    for tag, b_text, t0, b_rep in bases:
        try:
            out, total, inf = _improve(b_text, t0, budget, cx, objective, merge1q, rounds, reopt_gates, blocks3=blocks3)
            c = count_text(out)
            inf['result'] = c
            inf['bound'] = fu(total)
            inf['changed'] = out is not b_text
            info['candidates'][tag] = dict(inf)
            inf['base_report'] = b_rep
            if out is base or out == d_text:
                continue
            if total > limit:
                inf['why'] = 'bound exceeds eps %s' % eps
                continue
            if c[0] > cx_d:
                continue
            cands.append((c[0], c[1], tag, out, total, inf))
        except Exception as e:                   # any failure of a candidate: it is dropped
            info['candidates'][tag] = dict(why='%s: %s' % (type(e).__name__, str(e)[:300]))
    best = _pick(cands, trade_depth)
    kd = objective_key(objective, cx_d, dep_d, cx_d)
    kb = objective_key(objective, best[0], best[1], cx_d)
    if best[2] == 'dev' or kb is None or not kb < kd or best[0] > cx_d:
        info['kept'] = 'dev'
        return d_text, rep
    info['kept'] = best[2]
    info['best'] = (best[0], best[1])
    if not best[5]['changed']:
        # an unchanged base (only the Pauli base can be chosen so): its own exact proof and report stand
        best[5]['base_report'].update(best_stage=info, stage='best-' + best[2])
        return best[3], best[5]['base_report']
    rep['blocks_stage'] = dict(ran=True, **best[5]['blocks'])
    rep.update(status='PROVED-WITHIN-EPS', verification='proved-within-eps', bound_upper=fu(best[4]), eps=eps,
               stage='best-' + best[2], up_to_global_phase=True)
    return best[3], rep
