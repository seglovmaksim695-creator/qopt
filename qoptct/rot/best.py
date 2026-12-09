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


def _certified_step(text, step):
    """step(qc) -> (new qc or None, plan, info).  -> (new_text or None, bound Fraction, info).  The certificate runs on
    the written text as the standard reader reads it."""
    from qiskit import qasm2, qasm3
    from .blocks import read_text
    ver3 = not text.lstrip().startswith('OPENQASM 2')
    qc = read_text(text)
    out, plan, info = step(qc)
    if out is None:
        return None, Fraction(0), info
    txt = (qasm3 if ver3 else qasm2).dumps(out)
    qn = read_text(txt)
    cert = certify(gate_list(qc), gate_list(qn), plan, qc.num_qubits, qn.num_qubits)
    return txt, cert['total'], info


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


def optimize_best_text(text, version_out=None, budget=60.0, eps='1e-9', cx=True, objective='cx', merge1q=True,
                       rounds=ROUNDS_BEST, reopt_gates=REOPT_GATES):
    """-> (out_text or None, report).  None only when the plain optimizer could not prove anything AND no certified
    rewrite applied (the caller writes the input)."""
    from .cli import objective_key, optimize_text
    from .depth import count_text, schedule_text
    from .epsilon import to_fraction
    from .rigorous import fmt_up as fu
    d_text, rep = optimize_text(text, version_out, budget, False, cx=cx, objective=objective)
    base = d_text if d_text is not None else text
    info = dict(rounds=[], merge1q=None, schedule=None)
    rep['best_stage'] = info
    if d_text is None and version_out is not None:
        info['why'] = 'plain optimizer not proved and another output version asked: input written'
        return d_text, rep
    try:
        cx_d, dep_d = count_text(base)
    except Exception as e:
        info['why'] = 'count failed: %s' % type(e).__name__
        return d_text, rep
    total = _disc(rep) if d_text is not None else Fraction(0)
    cur, cur_cx = base, cx_d
    limit = to_fraction(eps)
    blk = dict(blocks=0, replaced=0, cx_before=0, cx_after=0)
    try:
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
                    o_cx = count_text(o_text)[0]
                    b_cx = count_text(cur)[0]
                    step['reopt_cx'] = (b_cx, o_cx)
                    if o_cx <= b_cx:
                        total += _disc(o_rep)
                        cur = o_text
            new_cx = count_text(cur)[0]
            step['cx'] = new_cx
            if new_cx >= cur_cx:
                cur_cx = new_cx
                break
            cur_cx = new_cx
        if merge1q:
            z_text, z_bound, z_info = _certified_step(cur, cz2cx_pass)
            m_text, m_bound, m_info = _certified_step(z_text if z_text is not None else cur, merge1q_pass)
            info['merge1q'] = m_info
            if m_text is None and z_text is not None:      # cz rewritten but nothing to merge: keep the cz text
                z_text = None
            if m_text is not None:
                total += z_bound + m_bound
                cur = m_text
                info['merge1q'].update(bound=fu(m_bound), cz=z_info.get('cz', 0))
    except (CertError, Exception) as e:          # any failure: the dev result stands (exact)
        info['why'] = '%s: %s' % (type(e).__name__, str(e)[:300])
        return d_text, rep
    if cur is base:
        return d_text, rep
    if total > limit:
        info['why'] = 'bound %s exceeds eps %s' % (fu(total), eps)
        return d_text, rep
    try:
        ver3 = not cur.lstrip().startswith('OPENQASM 2')
        st, sinfo = schedule_text(cur, ver3)
        info['schedule'] = sinfo
        if st is not None:
            cur = st
    except Exception as e:
        info['schedule'] = dict(why='%s: %s' % (type(e).__name__, str(e)[:200]))
    cx_t, dep_t = count_text(cur)
    info['dev'] = (cx_d, dep_d)
    info['best'] = (cx_t, dep_t)
    kd = objective_key(objective, cx_d, dep_d, cx_d)
    kt = objective_key(objective, cx_t, dep_t, cx_d)
    if kt is None or not kt < kd or cx_t > cx_d:
        info['kept'] = 'dev'
        return d_text, rep
    info['kept'] = 'best'
    rep['blocks_stage'] = dict(ran=True, **blk)
    rep.update(status='PROVED-WITHIN-EPS', verification='proved-within-eps', bound_upper=fu(total), eps=eps,
               stage=str(rep.get('stage')) + '+best', up_to_global_phase=True)
    return cur, rep
