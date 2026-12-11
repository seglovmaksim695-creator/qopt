# SPDX-License-Identifier: Apache-2.0
"""`qoptct rot fold IN.qasm -o OUT.qasm [--report r.json]`: read an OpenQASM 2/3 circuit with arbitrary (symbolic)
angles, merge rotations (phase folding), PROVE the written result against the input, write it.

The proof is made on the text that is written: the output file is read back (exact reading, no snapping) and proved
equal to the input (up to a global phase, reported) with qoptct.rot.sympath.prove.  Our reading follows the number
types of the standard (OpenQASM 3: `/` of two integers is integer division; see qasm.eval_expr).  In addition the
input and the written output are read a second time by a standard reader (Qiskit, qoptct.rot.stdcheck) and PROVED is
answered only when both readings agree with ours (gate by gate up to floating-point rounding, or as matrices).  The
report states `up_to_global_phase` (false only when the global phase is proved equal too).  If the proof or the
check does not succeed, the INPUT is written to the output path (byte for byte) and the report says why.
Exit codes: 0 result proved and written; 2 not proved, input written back; 3 usage / input error (nothing written).
"""
import argparse
import json
import sys
import time

from .angle import Ang
from .circuit import Unsupported
from .fold import fold
from .opt import cx_cost, name_gates, optimize_prims
from .qasm import QasmError, dumps, loads, prims_to_circ
from .stdcheck import check_text
from .sympath import prove

EXIT_OK, EXIT_NOT_PROVED, EXIT_INPUT = 0, 2, 3


def counts(prims):
    """Counts on the primitive form: phases by kind, CX (a phase on k wires costs 2(k-1) CX when written)."""
    c = dict(ph=0, clifford=0, t_like=0, arbitrary=0, cx=0, h=0, x=0, swap=0, cx_in_ladders=0)
    for p in prims:
        t = p[0]
        if t == 'ph':
            c['ph'] += 1
            A = p[2]
            if A.is_clifford():
                c['clifford'] += 1
            elif A.is_t_like():
                c['t_like'] += 1
            else:
                c['arbitrary'] += 1
            c['cx_in_ladders'] += 2 * (len(p[1]) - 1)
        elif t in c:
            c[t] += 1
    c['cx_total'] = c['cx'] + c['cx_in_ladders'] + 3 * c['swap']
    return c


_STD_IN = {}


def _check_input(text, c):
    """check_text(text, c) for the INPUT text, computed once per text (the same pure check is asked again by every stage
    of a ladder: Qiskit's OpenQASM 3 parser needs seconds at 30 qubits).  The output texts are never cached."""
    import copy
    key = (text, 'in')
    if key not in _STD_IN:
        if len(_STD_IN) >= 2:
            _STD_IN.clear()
        _STD_IN[key] = check_text(text, c)
    return copy.deepcopy(_STD_IN[key])


def fold_text(text, version_out=None, budget=60.0, exact=False, xform=None, named=False, prover=None, depth_mode=None):
    """-> (out_text or None, report dict).  out_text is None when the proof failed.  xform(n, prims) -> prims is the
    transformation (default: phase folding); named=True writes z/s/sdg/t/tdg for multiples of pi/4.  prover(n, out,
    ref, budget) -> dict(verdict=...) replaces qoptct.rot.sympath.prove (R7: the exact Pauli-frame normal form)."""
    t0 = time.time()
    rep = {}
    c = loads(text, terminal_measure='keep')
    ver_in = c.rec['qasm_version']
    ver = version_out or ver_in
    rep.update(version_in=ver_in, version_out=ver, qubits=c.n, gates_in=len(c.gates), reading=dict(c.rec),
               final_measurements=len(c.measures), parameters=sorted(c.params))
    std_in = _check_input(text, c)
    rep['standard_reader'] = dict(input=std_in)
    n, prims = c.prims()
    out = (xform or fold)(n, prims)
    rep['before'] = counts(prims)
    rep['after'] = counts(out)
    pg = 'p' if ver == 3 else 'u1'
    last = None
    if not std_in['agree']:
        rep.update(status='NOT_PROVED', why='the standard reader (Qiskit) does not confirm our reading of the INPUT: '
                   + str(std_in['why']))
        rep['time'] = round(time.time() - t0, 3)
        return None, rep
    from .depth import writer_variants
    for ex, (wtag, wgates) in [(e, v) for e in ((exact,) if exact else (False, True))
                               for v in writer_variants(n, out, pg, c, named, depth_mode)]:
        oc = prims_to_circ(n, out, pg, c.params, None, c.measures, c.ncl)
        oc.gates = wgates
        if getattr(wgates, 'gph', None) is not None:
            oc.gphase = oc.gphase + wgates.gph            # D2: native-rotation rewriting changes the global phase
        wrec = {}
        out_text = dumps(oc, ver, exact=ex, wrec=wrec, allow_free_params=True)
        c2 = loads(out_text, snap=False, terminal_measure='keep')
        n2, prims2 = c2.prims()
        if c2.n != c.n or c2.measures != c.measures:
            raise AssertionError('internal error: written circuit has a different register or measurements')
        r = (prover or prove)(n, prims2, prims, budget)
        wr = dict(wrec)
        if 'render_err' in wr:
            wr['render_err'] = float(wr['render_err'])
        last = dict(exact_angles=ex, writer=dict(wr, layout=wtag), proof={k: v for k, v in r.items() if k != 'tried'},
                    tried=r.get('tried'))
        if r['verdict'] == 'PROVED':
            std_out = check_text(out_text, c2)
            last['standard_reader_output'] = std_out
            if not std_out['agree']:
                last['why'] = ('proved on our reading, but the standard reader (Qiskit) does not confirm it: '
                              + str(std_out['why']))
                continue
            rep['standard_reader']['output'] = std_out
            if std_in.get('discrepancy') is not None and std_out.get('discrepancy') is not None:
                from .epsilon import upper_float
                # FIX5 (AUD5 H1): PROVED here allows our reading to differ from Qiskit's by up to 1e-9 rad per file
                rep['reader_discrepancy'] = upper_float(std_in['discrepancy'] + std_out['discrepancy'])
            # equality INCLUDING the global phase is claimed only when nothing about the phase is uncertain
            exact_phase = (r.get('global_phase_zero') is True and std_in['phase_agree'] and std_out['phase_agree']
                           and ver == 3 and ver_in == 3 and not c.rec.get('n_phase_convention')
                           and not c2.rec.get('n_phase_convention'))
            rep['up_to_global_phase'] = not exact_phase
            rep.update(status='PROVED', verification='proved-exact', **last)
            rep['gates_out'] = len(oc.gates)
            from .depth import gate_depth
            rep['depth_written'] = gate_depth(wgates)
            rep['time'] = round(time.time() - t0, 3)
            return out_text, rep
    rep.update(status='NOT_PROVED', verification='input-returned', **last)
    rep['time'] = round(time.time() - t0, 3)
    return None, rep


def _read(path):
    try:
        with open(path, encoding='utf-8') as fh:
            return fh.read()
    except (OSError, UnicodeDecodeError) as e:
        print('error: cannot read %s: %s' % (path, e), file=sys.stderr)
        return None


def _dump_report(path, rep):
    if path:
        with open(path, 'w', encoding='utf-8') as fh:
            json.dump(rep, fh, indent=1, default=str)


def _main_check(a):
    from .epsilon import check_texts
    ref, real = _read(a.ref), _read(a.real)
    if ref is None or real is None:
        return EXIT_INPUT
    try:
        rep = check_texts(ref, real, a.eps, a.budget, a.ulps)
    except (Unsupported, QasmError, ValueError) as e:
        print('error: %s: %s' % (type(e).__name__, e), file=sys.stderr)
        return EXIT_INPUT
    rep.update(ref=a.ref, real=a.real)
    code = EXIT_OK if rep['status'] in ('PROVED', 'PROVED-WITHIN-EPS') else EXIT_NOT_PROVED
    rep['exit_code'] = code
    _dump_report(a.report, rep)
    b = rep.get('bound', {})
    if rep['status'] == 'PROVED-WITHIN-EPS':
        print('PROVED-WITHIN-EPS %s: rigorous bound %s (up to a global phase), twin proved by %s'
              % (a.eps, b.get('total_upper'), rep['proof'].get('method')))
    elif rep['status'] == 'PROVED':
        print('PROVED (exact, up to a global phase) by %s' % rep['proof'].get('method'))
    else:
        print('NOT PROVED: %s' % rep.get('why'))
    return code


def _main_synth(a):
    from .synth import synth_text
    text = _read(a.input)
    if text is None:
        return EXIT_INPUT
    try:
        out_text, rep = synth_text(text, a.eps, fold_first=not a.no_fold, version_out=a.qasm, budget=a.budget)
    except (Unsupported, QasmError, ValueError) as e:
        print('error: %s: %s' % (type(e).__name__, e), file=sys.stderr)
        return EXIT_INPUT
    rep.update(input=a.input, output=a.output)
    with open(a.output, 'w', encoding='utf-8') as fh:
        fh.write(out_text if out_text is not None else text)
    code = EXIT_OK if out_text is not None else EXIT_NOT_PROVED
    rep['exit_code'] = code
    _dump_report(a.report, rep)
    if out_text is not None:
        print('PROVED-WITHIN-EPS %s: %d rotations -> T count %d, rigorous total bound %s'
              % (a.eps, rep['rotations'], rep['t_count'], rep['bound']['total_upper']))
    else:
        print('NOT PROVED: %s; the input was written to %s unchanged' % (rep.get('why'), a.output))
    return code

def objective_key(objective, cx, depth, cx_in=None, depth_in=None):
    """Sort key of a proved candidate (smaller is better); None = not allowed.  cx: CX first (depth only breaks ties);
    depth: depth first, CX never above the input's; balanced: CX + depth; auto (Q2): fewest CX among the results that are not
    deeper than the input (depth_in), those that are deeper rank after all that are not."""
    if objective == 'auto':
        return (depth_in is not None and depth > depth_in, cx, depth)
    if objective == 'depth':
        return None if (cx_in is not None and cx > cx_in) else (depth, cx)
    if objective == 'balanced':
        return (cx + depth, cx)
    return (cx, depth)


def optimize_text(text, version_out=None, budget=60.0, exact=False, cx=True, objective='cx', layout=True, guard=True):
    """`_optimize_core` plus the D2 input guard (a result deeper than the input without fewer CX is replaced by the input)."""
    out_text, rep = _optimize_core(text, version_out, budget, exact, cx, objective, layout)
    if out_text is not None and guard:
        from .depth import input_guard
        out_text, rep = input_guard(text, out_text, rep, objective, objective_key)
    return out_text, rep


def _optimize_core(text, version_out=None, budget=60.0, exact=False, cx=True, objective='cx', layout=True):
    """Optimizer with a ladder: full result (fold + cancel + CX pass), else fold only; each is PROVED against the input
    or dropped.  -> (out_text or None, report).  Report 'stage': full | fold-only | none.
    objective (D1): cx (default) = the result with the fewest CX (as before; the written layout is the shallowest of
    several exactly equivalent layouts); depth / balanced: both stages are proved and the one with the smaller depth
    (depth: CX never above the input's; balanced: CX + depth) is returned."""
    def full(n, prims):
        return optimize_prims(n, prims, cx=cx)
    stages = [('full', full, True), ('fold-only', fold, True)]
    tried = []
    results = []
    for name, xf, named in stages:
        out_text, rep = fold_text(text, version_out, budget, exact, xform=xf, named=named, depth_mode='free' if layout else None)
        tried.append((name, rep.get('status'), rep.get('why')))
        if out_text is not None:
            rep['stage'] = name
            rep['stages_tried'] = tried
            if objective == 'cx':
                return out_text, rep
            results.append((out_text, rep))
            continue
        if rep.get('status') == 'NOT_PROVED' and 'standard reader' in str(rep.get('why', '')) and 'INPUT' in str(rep.get('why', '')):
            break
    if results:
        cx_in = results[0][1]['before']['cx_total']
        scored = [(objective_key(objective, r['after']['cx_total'], r['depth_written'], cx_in), i) for i, (_, r) in enumerate(results)]
        ok = [s for s in scored if s[0] is not None]
        i = min(ok)[1] if ok else 0
        for _, r in results:
            r['stages_tried'] = tried
        if not ok:        # nothing allowed by the objective: the CX-best (first) result
            i = 0
        results[i][1]['objective'] = objective
        return results[i]
    rep['stage'] = 'none'
    rep['stages_tried'] = tried
    return None, rep


def frame_prover(n, out_prims, ref_prims, budget=60.0):
    """Exact Pauli-frame normal form (qoptct.rot.pauliframe, no angle bound): PROVED only for equal normal forms."""
    from .pauliframe import prove_frame
    r = prove_frame(n, out_prims, ref_prims, with_bound=False)
    return r if r['verdict'] == 'PROVED' else dict(r, verdict='UNKNOWN')


# --fast: phase 1 = whole-circuit resynthesis repeated (<= rounds, budget `work`); phase 2 = windows ks2 (budget `work2`);
# budgets are counted in rotations resynthesised (paulisynth.set_work_limit), not in seconds
FAST = dict(work=4000, max_window=700, ks=(None,), rounds=8, opt_start=False, work2=500, ks2=(32, 16, 8, 4, 2, 1), rounds2=2)


def pauli_text(text, version_out=None, budget=60.0, exact=False, pauli_budget=120.0, fast=None, objective='auto'):
    """`_pauli_core` plus the D2 input guard."""
    out_text, rep = _pauli_core(text, version_out, budget, exact, pauli_budget, fast, objective)
    if out_text is not None:
        from .depth import input_guard
        out_text, rep = input_guard(text, out_text, rep, objective, objective_key)
    return out_text, rep


def _pauli_core(text, version_out=None, budget=60.0, exact=False, pauli_budget=120.0, fast=None, objective='auto'):
    """R7 ladder: Pauli-rotation resynthesis (qoptct.rot.paulisynth, new H / CX skeleton) PROVED by the exact
    Pauli-frame normal form; it is kept only if (CX, rotations) is lexicographically smaller than for the result of
    `rot optimize` (which is PROVED by its own ladder) -- otherwise the `rot optimize` result, else nothing.  Report 'stage':
    pauli | optimize-full | optimize-fold-only | none; 'candidates' gives the CX of each proved candidate."""
    from .fold import fold as _fold
    from .opt import cancel as _cancel
    from .paulisynth import pauli_optimize_rounds
    from .depth import prims_depth, prims_depth_acc
    INF = (float('inf'), float('inf'))
    cx_in = [None]
    depth_in = [None]
    acc_in = [None]
    d_text = [None]
    if objective == 'auto':          # the bar is the depth of the INPUT TEXT (what the user has), not of the best rewriting of it
        from .depth import count_text
        try:
            d_text[0] = count_text(text)[1] - (1 if 'measure' in text else 0)
        except Exception:
            pass
    sub_obj = 'cx' if objective == 'auto' else objective       # `rot optimize` knows cx | depth | balanced

    def kf(n, p):                 # D1: candidate key (CX, depth) / (depth, CX) / (CX + depth, CX); never None
        return objective_key(objective, cx_cost(p), prims_depth(n, p), cx_in[0], depth_in[0]) or INF

    def light(n, p):
        return _fold(n, _cancel(_fold(n, p)))

    def xf(n, prims):
        # starts: the input itself and the `rot optimize` result (its CX pass may already have merged CX blocks);
        # a third start when the normal form merges rotations (equal Paulis across commuting ones): the whole circuit
        # re-synthesised from the merged list, so that the merges are not lost between windows
        from .paulisynth import SynthFailed, best_resynth, clear_cache, network, set_work_limit
        clear_cache()                       # window cache is keyed by id(light): never carry it across calls
        fa = dict(FAST, **fast) if isinstance(fast, dict) else (FAST if fast else None)
        set_work_limit(fa['work'] if fa else None, fa['max_window'] if fa else None)
        kw = dict(ks=fa['ks']) if fa else {}

        cx_in[0] = cx_cost(prims)
        depth_in[0] = prims_depth(n, prims)
        acc_in[0] = prims_depth_acc(n, prims)
        if d_text[0] is not None:
            acc_in[0] = max(acc_in[0], d_text[0])

        def key(p):                 # final choice among finished candidates: the accurate (writer-like) depth
            c = counts(p)
            k = (kf(n, p) if objective == 'cx' else
                 objective_key(objective, cx_cost(p), prims_depth_acc(n, p), cx_in[0], acc_in[0]) or INF)
            return k + (c['arbitrary'] + c['t_like'],)
        starts = [prims] if (fa and not fa['opt_start']) else [prims, optimize_prims(n, prims)]
        nin = sum(1 for p in prims if p[0] == 'ph' and not p[2].is_clifford())
        try:
            if len(network(n, prims)[1]) < nin:
                starts.append(best_resynth(n, prims, post=light)[0])
        except SynthFailed:
            pass
        best = optimize_prims(n, prims) if fa else None       # fast: `rot optimize` result as a candidate
        # objective cx / auto: the CX-only search (as before D1) runs first, then the depth-aware one; final choice by key
        def kbal(n_, p):          # Q2: the smooth CX + depth key finds window combinations that the lexicographic key cannot reach
            return objective_key('balanced', cx_cost(p), prims_depth(n_, p)) or INF
        def kfc(n_, p):           # the dev key: CX first, depth only breaks ties
            return objective_key('cx', cx_cost(p), prims_depth(n_, p)) or INF

        def devkey(p):
            c = counts(p)
            return kfc(n, p) + (c['arbitrary'] + c['t_like'],)

        def search(keys, best, kk=key):
            for start in starts:
                for sk in keys:
                    cur = pauli_optimize_rounds(n, start, rounds=fa['rounds'] if fa else 3, budget=pauli_budget / len(starts),
                                                post=light, final=light, key=sk, **kw)
                    if fa and fa['work2']:
                        set_work_limit(fa['work2'], fa['max_window'])
                        cur = pauli_optimize_rounds(n, cur, rounds=fa['rounds2'], budget=pauli_budget / len(starts),
                                                    post=light, final=light, ks=fa['ks2'], key=sk)
                        set_work_limit(fa['work'], fa['max_window'])
                    cur = optimize_prims(n, cur)
                    if best is None or kk(cur) < kk(best):
                        best = cur
            return best
        if objective == 'cx':
            best = search((None, kf), best)
        elif objective == 'auto':
            # Q2 rule: first the result of the CX-only search (as in dev); it is returned when it is not deeper than the input,
            # the depth-aware candidates are tried only when it is deeper
            dev_best = search((None, kfc), best, devkey)
            if dev_best is not None and prims_depth_acc(n, dev_best) <= acc_in[0]:
                return dev_best
            best = search((kf, kbal), dev_best)
        else:
            best = search((kf,), best)
        if objective != 'cx':
            # Q2: depth-aware layered synthesis (commuting layers, parallel rotations), CX-saving windows within the depth cap
            from .paulilayers import hybrid
            cap = depth_in[0] if objective == 'auto' else None      # None: no depth added to the layered result
            for cstart in starts[:1]:
                try:
                    cur = hybrid(n, cstart, cap, post=light)
                except SynthFailed:
                    continue
                for cc in (cur, optimize_prims(n, cur)):
                    if best is None or key(cc) < key(best):
                        best = cc
        return best
    cands = {}
    if fast:
        # fast: the Pauli result already contains the `rot optimize` clean-up as one of its candidates (see xf), so the
        # separate `rot optimize` run (with its own proof and reading checks) is made only when Pauli is not proved
        try:
            p_text, p_rep = fold_text(text, version_out, budget, exact, xform=xf, named=True, prover=frame_prover, depth_mode='free')
        except Exception as e:
            p_text, p_rep = None, dict(status='NOT_PROVED', why='pauli resynthesis failed: %r' % e)
        if p_text is not None:
            p_rep['stage'] = 'pauli'
            p_rep['candidates'] = {'pauli': p_rep['after']['cx_total']}
            return p_text, p_rep
    o_text, o_rep = optimize_text(text, version_out, budget, exact, objective=sub_obj)
    if fast:
        o_rep['stage'] = ('optimize-' + o_rep['stage']) if o_text is not None else 'none'
        o_rep['pauli_attempt'] = dict(status=p_rep.get('status'), why=p_rep.get('why'))
        return o_text, o_rep
    if o_text is not None:
        cands['optimize-' + o_rep['stage']] = o_rep['after']['cx_total']
    try:
        p_text, p_rep = fold_text(text, version_out, budget, exact, xform=xf, named=True, prover=frame_prover, depth_mode='free')
    except Exception as e:                      # any failure of the resynthesis: fall back, never crash
        p_text, p_rep = None, dict(status='NOT_PROVED', why='pauli resynthesis failed: %r' % e)
    if p_text is not None:
        cands['pauli'] = p_rep['after']['cx_total']
    d_in = [None]
    if objective == 'auto':
        from .depth import count_text
        try:
            d_in[0] = count_text(text)[1]
        except Exception:
            d_in[0] = None

    def rkey(r):
        k = objective_key(objective, r['after']['cx_total'], r.get('depth_written', 0), r['before']['cx_total'], d_in[0]) or INF
        return k + (r['after']['arbitrary'] + r['after']['t_like'],)
    if p_text is not None and (o_text is None or rkey(p_rep) < rkey(o_rep)):
        p_rep['stage'] = 'pauli'
        p_rep['candidates'] = cands
        return p_text, p_rep
    o_rep['stage'] = ('optimize-' + o_rep['stage']) if o_text is not None else 'none'
    o_rep['candidates'] = cands
    o_rep['pauli_attempt'] = dict(status=p_rep.get('status'), why=p_rep.get('why'))
    return o_text, o_rep


def main(argv):
    p = argparse.ArgumentParser(prog='qoptct rot', description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest='cmd', required=True)
    f = sp.add_parser('fold', help='merge rotations (phase folding) and prove the written result',
                      description=fold.__doc__)
    f.add_argument('input', help='OpenQASM 2 or 3 file')
    f.add_argument('-o', '--output', required=True, help='output file (same OpenQASM version as the input unless --qasm)')
    f.add_argument('--report', help='write a JSON report here')
    f.add_argument('--qasm', type=int, choices=[2, 3], help='output version (default: the version of the input)')
    f.add_argument('--budget', type=float, default=60.0, help='seconds for the proof (default 60)')
    f.add_argument('--exact-angles', action='store_true',
                   help='print radian constants that are not floats as exact fractions n.0/d.0 (default: float if the '
                        'plain float rendering also proves)')
    c = sp.add_parser('check', help='is REAL equal to REF exactly (PROVED) or within a rigorous eps (PROVED-WITHIN-EPS)?',
                      description='Compare REAL (e.g. the float output of another compiler) with REF.  Each float of '
                      'REAL is snapped to the nearest candidate (k pi/4, +-a, +-a+-b with a, b angles of REF, within '
                      '--ulps units in the last place) to build an exact twin; the twin must be PROVED equal to REF and '
                      'the rigorous bound ||REAL - twin|| (operator norm, up to a global phase) must be <= --eps.  '
                      'Exit 0 PROVED or PROVED-WITHIN-EPS, 2 not proved, 3 input error.')
    c.add_argument('ref', help='reference OpenQASM 2/3 file (e.g. the input of the compiler)')
    c.add_argument('real', help='OpenQASM 2/3 file to check (e.g. the output of the compiler)')
    c.add_argument('--eps', default='1e-12', help='allowed distance (decimal text, exact; default 1e-12)')
    c.add_argument('--ulps', type=int, default=64, help='snap tolerance in units in the last place (default 64)')
    c.add_argument('--budget', type=float, default=60.0, help='seconds for the proof of the twin (default 60)')
    c.add_argument('--report', help='write a JSON report here')
    s = sp.add_parser('synth', help='synthesise every arbitrary rotation in Clifford+T with a rigorous total error',
                      description='Fold rotations, then replace every rotation that is not a multiple of pi/4 by a '
                      'Clifford+T word (Ross-Selinger gridsynth via Qiskit); certificate checked independently: exact '
                      'word matrices, rigorous bound, exact twin PROVED.  Exit 0 PROVED-WITHIN-EPS (output written), '
                      '2 not proved (the INPUT is written to the output path), 3 input error.')
    s.add_argument('input', help='OpenQASM 2 or 3 file without parameters')
    s.add_argument('-o', '--output', required=True)
    s.add_argument('--eps', default='1e-10', help='total allowed distance for the whole circuit (default 1e-10)')
    s.add_argument('--no-fold', action='store_true', help='do not merge rotations before the synthesis')
    s.add_argument('--qasm', type=int, choices=[2, 3], help='output version (default: the version of the input)')
    s.add_argument('--budget', type=float, default=60.0, help='seconds for the proof of the twin (default 60)')
    s.add_argument('--report', help='write a JSON report (with the certificate) here')

    o = sp.add_parser('optimize', help='fold + Clifford cleanup + inverse cancellation + CX pass; every output proved',
                      description=optimize_text.__doc__)
    o.add_argument('input', help='OpenQASM 2 or 3 file')
    o.add_argument('-o', '--output', required=True, help='output file')
    o.add_argument('--report', help='write a JSON report here')
    o.add_argument('--qasm', type=int, choices=[2, 3], help='output version (default: the version of the input)')
    o.add_argument('--budget', type=float, default=60.0, help='seconds for each proof (default 60)')
    o.add_argument('--exact-angles', action='store_true', help='see rot fold')
    o.add_argument('--no-cx', action='store_true', help='skip the CX pass')
    o.add_argument('--blocks', action='store_true',
                   help='after the proved optimizer, re-synthesise 2-qubit blocks (KAK, <= 3 CX) with a rigorous '
                        'certificate; a changed result is PROVED-WITHIN-EPS (see qoptct.rot.blocks)')
    o.add_argument('--objective', choices=['cx', 'depth', 'balanced'], default='cx',
                   help='cx (default): fewest CX, depth only where it costs no CX; depth: smallest depth, CX never above the '
                        'input; balanced: a change is accepted when the CX saved >= the depth added')
    o.add_argument('--best', action='store_true',
                   help='T1: the proved optimizer, then certified 2-qubit block re-synthesis and re-optimization repeated '
                        'to a fixed point, single-qubit runs merged into one u gate, commutation scheduling; returned only '
                        'if better than the plain result by (CX, depth); a changed result is PROVED-WITHIN-EPS (see '
                        'qoptct.rot.best)')
    o.add_argument('--no-merge1q', action='store_true', help='with --best: keep single-qubit runs as they are')
    o.add_argument('--trade-depth', action='store_true',
                   help='with --best: allow MORE CX than the --blocks result when the depth saved is larger than the '
                        'CX added (the 0.11 rule); default: the fewest CX, then the least depth')
    o.add_argument('--no-blocks3', action='store_true', help='with --best: skip the blocks on three wires')
    o.add_argument('--eps', default='1e-9', help='with --blocks / --best: largest allowed total distance (default 1e-9)')
    q = sp.add_parser('pauli', help='R7: Pauli-rotation resynthesis (new H / CX skeleton), proved by the exact '
                      'Pauli-frame normal form; falls back to rot optimize', description=pauli_text.__doc__)
    q.add_argument('input', help='OpenQASM 2 or 3 file')
    q.add_argument('-o', '--output', required=True, help='output file')
    q.add_argument('--report', help='write a JSON report here')
    q.add_argument('--qasm', type=int, choices=[2, 3], help='output version (default: the version of the input)')
    q.add_argument('--budget', type=float, default=60.0, help='seconds for each proof (default 60)')
    q.add_argument('--fast', type=int, nargs='?', const=FAST['work'], default=0, metavar='WORK',
                   help='fast mode: one start, fewer window sizes, 2 rounds, and a budget of WORK resyntheses (default %d); '
                   'counted in work, not seconds, so the result does not depend on machine load' % FAST['work'])
    q.add_argument('--pauli-budget', type=float, default=120.0, help='budget of the resynthesis rounds in seconds-equivalents of work (default 120; counted in work, not by the clock)')
    q.add_argument('--objective', choices=['auto', 'cx', 'depth', 'balanced'], default='auto',
                   help='auto (default): fewest CX among the results that are not deeper than the input (Q2); '
                        'cx: fewest CX, depth only where it costs no CX; depth: smallest depth, CX never above the '
                        'input; balanced: a change is accepted when the CX saved >= the depth added')
    q.add_argument('--exact-angles', action='store_true', help='see rot fold')
    try:
        a = p.parse_args(argv)
    except SystemExit as e:
        return EXIT_INPUT if e.code else 0
    if a.cmd == 'check':
        return _main_check(a)
    if a.cmd == 'synth':
        return _main_synth(a)
    try:
        with open(a.input, encoding='utf-8') as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError) as e:
        print('error: cannot read %s: %s' % (a.input, e), file=sys.stderr)
        return EXIT_INPUT
    try:
        if a.cmd == 'optimize' and a.best:
            from .best import optimize_best_text
            out_text, rep = optimize_best_text(text, a.qasm, a.budget, a.eps, cx=not a.no_cx, objective=a.objective,
                                               merge1q=not a.no_merge1q, trade_depth=a.trade_depth,
                                               **({'blocks3': 0} if a.no_blocks3 else {}))
        elif a.cmd == 'optimize' and a.blocks:
            from .blocks import optimize_blocks_text
            out_text, rep = optimize_blocks_text(text, a.qasm, a.budget, a.eps, cx=not a.no_cx, objective=a.objective)
        elif a.cmd == 'optimize':
            out_text, rep = optimize_text(text, a.qasm, a.budget, a.exact_angles, cx=not a.no_cx, objective=a.objective)
        elif a.cmd == 'pauli':
            out_text, rep = pauli_text(text, a.qasm, a.budget, a.exact_angles, a.pauli_budget,
                                       fast=(dict(work=a.fast) if a.fast else None), objective=a.objective)
        else:
            out_text, rep = fold_text(text, a.qasm, a.budget, a.exact_angles)
    except (Unsupported, QasmError) as e:
        print('error: %s: %s' % (type(e).__name__, e), file=sys.stderr)
        return EXIT_INPUT
    rep['input'] = a.input
    rep['output'] = a.output
    if out_text is not None:
        with open(a.output, 'w', encoding='utf-8') as fh:
            fh.write(out_text)
        code = EXIT_OK
        b, af = rep['before'], rep['after']
        if rep.get('status') == 'PROVED-WITHIN-EPS':
            bs = rep['blocks_stage']
            msg = ('PROVED-WITHIN-EPS (rigorous bound %s, up to a global phase): %d of %d blocks re-synthesised, '
                   'block CX %d -> %d' % (rep['bound_upper'], bs['replaced'], bs['blocks'], bs['cx_before'], bs['cx_after']))
        else:
            msg = ('PROVED (%s, %.2fs): phases %d -> %d, arbitrary %d -> %d, T-like %d -> %d, CX %d -> %d'
                   % (rep['proof'].get('method'), rep['proof'].get('time', 0), b['ph'], af['ph'], b['arbitrary'],
                      af['arbitrary'], b['t_like'], af['t_like'], b['cx_total'], af['cx_total']))
    else:
        with open(a.output, 'w', encoding='utf-8') as fh:
            fh.write(text)
        code = EXIT_NOT_PROVED
        rep['note'] = 'the folded circuit could not be proved equal to the input; the INPUT was written to the output path'
        msg = 'NOT PROVED: the input was written to %s unchanged' % a.output
    rep['exit_code'] = code
    if a.report:
        with open(a.report, 'w', encoding='utf-8') as fh:
            json.dump(rep, fh, indent=1, default=str)
    print(msg)
    return code


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
