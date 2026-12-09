# SPDX-License-Identifier: Apache-2.0
"""`qoptct check IN OUT` (V12): the output OUT of a foreign compiler (Qiskit, TKET, PyZX, ...) against its input IN.

Statuses (the only four):
  PROVED             OUT == IN exactly, up to a global phase (exact twin of OUT is OUT itself, bound 0, both files
                     confirmed by the standard reader).
  PROVED-WITHIN-EPS  a twin of OUT is proved equal to IN and a RIGOROUS bound of ||OUT - IN|| (operator norm, up to a
                     global phase) is <= eps (qoptct.rot.epsilon; no floating point in the bound).
  REFUTED            the standard reader (Qiskit) gives different results on a concrete input state (counterexample),
                     distance > max(1e-6, eps) (qoptct.check.refute).
  UNKNOWN            anything else.  This is the default answer; every failed stage is listed.
Order of the stages: standard-reader gate -> aligned path sums -> Pauli-frame normal form -> miter -> epsilon status
(the bound is always computed with the twin; the stages differ only in how the twin is proved equal to IN) ->
skeleton walk (V21, qoptct.rot.skelwalk; only when everything before failed: re-synthesised 2-qubit blocks and 1-qubit
chains, rigorous 4x4 block bounds; PROVED-WITHIN-EPS only, or REFUTED by a rigorous lower bound > max(1e-6, eps)) ->
numerical refutation.
Qubit permutation: never guessed.  `perm` = [p0, p1, ...] says "qubit i of IN is on wire p[i] of OUT" (a compiler
that routed or elided swaps); the swaps that undo it are appended to the TEXT of OUT before anything is read, so the
standard reader sees the same circuit.  The report states the permutation.
"""
import re
import time
from fractions import Fraction

from ..rot.circuit import Unsupported
from ..rot.epsilon import (STATUS_EPS, TwinMismatch, add_proof_bound, bound_pairs, decide, reader_disc, snap_twin,
                           strip_gph, to_fraction, upper_float)
from ..rot.qasm import QasmError, loads
from ..rot.rigorous import fmt_up

STATUSES = ('PROVED', 'PROVED-WITHIN-EPS', 'REFUTED', 'UNKNOWN')
EXIT = {'PROVED': 0, 'PROVED-WITHIN-EPS': 0, 'REFUTED': 1, 'UNKNOWN': 2}


class PermError(ValueError):
    pass


def parse_perm(s, n=None):
    """'2,0,1' or a list -> list of ints, a permutation of range(n)."""
    try:
        p = [int(x) for x in (s.replace(' ', '').split(',') if isinstance(s, str) else s)]
    except ValueError:
        raise PermError('the permutation must be a comma-separated list of integers')
    if sorted(p) != list(range(len(p))) or (n is not None and len(p) != n):
        raise PermError('not a permutation of 0..%d' % ((n if n is not None else len(p)) - 1))
    return p


def swaps_for(perm):
    """Swaps (a, b) that bring logical qubit i from wire perm[i] back to wire i."""
    at = [0] * len(perm)
    for i, w in enumerate(perm):
        at[w] = i
    out = []
    for w in range(len(perm)):
        while at[w] != w:
            j = at[w]
            out.append((w, j))
            at[w], at[j] = at[j], at[w]
    return out


def apply_perm_text(text, perm):
    """Append the undoing swaps to the OpenQASM text.  Raises PermError when this is not possible."""
    regs = re.findall(r'\bqreg\s+(\w+)\s*\[\s*(\d+)\s*\]', text)
    regs += [(b, a) for a, b in re.findall(r'\bqubit\s*\[\s*(\d+)\s*\]\s*(\w+)', text)]
    if len(regs) != 1 or int(regs[0][1]) != len(perm):
        raise PermError('a permutation needs exactly one quantum register of %d qubits in OUT' % len(perm))
    if re.search(r'\b(measure|reset)\b', text):
        raise PermError('a permutation cannot be applied to a circuit with measurements')
    name = regs[0][0]
    # The appended `swap` must be the library swap.  If OUT itself defines (or declares) a gate called swap, the
    # appended lines would mean whatever OUT says (AUD6 H3: an empty user `gate swap a, b { }` made both OUT and
    # OUT+perm "PROVED"), so such a file is refused.  Comments are removed first (they may hide the definition).
    bare = re.sub(r'//[^\n]*', ' ', re.sub(r'/\*.*?\*/', ' ', text, flags=re.S))
    if re.search(r'\b(gate|opaque|def|defcal|cal)\s+swap\b', bare):
        raise PermError('OUT defines its own gate called swap: --perm cannot be applied (the appended swap would be '
                        'that gate, not the library SWAP)')
    return text.rstrip('\n') + '\n' + ''.join('swap %s[%d],%s[%d];\n' % (name, a, name, b) for a, b in swaps_for(perm))


def _stage(rep, name, verdict, t, why=None):
    rep['stages'].append(dict(stage=name, verdict=verdict, time=round(t, 3), why=why))


def _prove_ordered(rep, n, twin, ref, budget, eps=None):
    """aligned -> pauli-frame -> miter.  -> proof dict with verdict PROVED / PROVED_UP_TO_BOUND / UNKNOWN."""
    from ..rot.pauliframe import prove_frame
    from ..rot.sympath import prove, prove_aligned
    end = time.time() + budget
    t = time.time()
    r = prove_aligned(n, twin, ref, min(budget, max(5.0, budget * 0.15)))
    _stage(rep, 'aligned', r['verdict'], time.time() - t, None if r['verdict'] == 'PROVED' else str(r.get('why')))
    if r['verdict'] == 'PROVED':
        return r
    t = time.time()
    f = prove_frame(n, twin, ref, with_bound=True, tiny_max=None if eps is None else float(eps))
    _stage(rep, 'pauli-frame', f['verdict'], time.time() - t, None if f['verdict'].startswith('PROVED') else f.get('why'))
    if f['verdict'] in ('PROVED', 'PROVED_UP_TO_BOUND'):
        return f
    left = end - time.time()
    if left <= 0.5:
        _stage(rep, 'miter', 'SKIPPED', 0.0, 'time budget exhausted')
        return dict(verdict='UNKNOWN', why='time budget exhausted')
    t = time.time()
    m = prove(n, twin, ref, left, skip_aligned=True)
    _stage(rep, 'miter', m['verdict'], time.time() - t,
           None if m['verdict'] == 'PROVED' else '; '.join('%s: %s' % (a, b) for a, b in (m.get('tried') or [])[:6]))
    return m


def _finish(rep, status, why, t0):
    rep['status'] = status
    if why:
        rep['why'] = why
    rep['exit_code'] = EXIT[status]
    rep['time'] = round(time.time() - t0, 3)
    return rep


def check_texts(ref_text, out_text, eps='1e-12', budget=30.0, perm=None, ulps=64, refute=True, refute_budget=20.0):
    """-> report dict, report['status'] in STATUSES.  Never raises for bad circuits (they give UNKNOWN); raises
    ValueError / PermError only for a bad eps or a bad permutation."""
    t0 = time.time()
    eps_f = to_fraction(eps)
    rep = dict(eps=str(eps_f), eps_text=str(eps), up_to_global_phase=True, norm='operator norm, minimised over a global phase',
               permutation=None, stages=[], notes=[])
    if perm is not None:
        perm = parse_perm(perm)
        sw = swaps_for(perm)
        rep['permutation'] = dict(perm=perm, swaps_appended=sw,
                                  meaning='qubit i of IN is on wire perm[i] of OUT; the swaps undo it')
        out_text = apply_perm_text(out_text, perm)
        if sw:
            try:
                tail = loads(out_text, snap=False, terminal_measure='keep').gates[-len(sw):]
            except Exception:  # noqa: BLE001 -- the main reading below reports the real problem
                tail = None
            if tail is not None and [(g[0], tuple(sorted(g[1]))) for g in tail] != [('swap', tuple(sorted(x))) for x in sw]:
                raise PermError('the appended swaps are not read as library swaps in OUT (OUT redefines swap?)')
    why_unknown = []
    try:
        res = _prove_pair(rep, ref_text, out_text, eps_f, budget, ulps)
    except (Unsupported, QasmError, ValueError) as e:
        res = None
        why_unknown.append('our reader cannot handle the files: %s: %s' % (type(e).__name__, str(e)[:200]))
    if res is not None and res[0] in ('PROVED', STATUS_EPS):
        return _finish(rep, res[0], None, t0)
    if res is not None and res[0] == 'REFUTED':
        return _finish(rep, 'REFUTED', res[1], t0)
    if res is not None:
        why_unknown.append(res[1])
    if refute:
        from .refute import refute as _refute
        t = time.time()
        r = _refute(ref_text, out_text, float(eps_f), time.time() + refute_budget)
        _stage(rep, 'refutation', 'REFUTED' if r['refuted'] else 'no conclusion', time.time() - t, r['why'])
        if r['refuted']:
            rep['counterexample'] = dict(r['counterexample'], distance=r['distance'])
            return _finish(rep, 'REFUTED', r['why'], t0)
        why_unknown.append(r['why'])
    return _finish(rep, 'UNKNOWN', ' | '.join(w for w in why_unknown if w), t0)


def _prove_pair(rep, ref_text, out_text, eps, budget, ulps):
    """-> (status, why) ; status 'PROVED' / STATUS_EPS / 'NOT_PROVED'."""
    from ..rot.stdcheck import check_text
    ref_x = loads(ref_text, snap=False, terminal_measure='keep')
    ref_s = loads(ref_text, snap=True, terminal_measure='keep')
    real = loads(out_text, snap=False, terminal_measure='keep')
    rep.update(qubits=ref_x.n, gates_in=len(ref_x.gates), gates_out=len(real.gates))
    disc = {}
    for tag, text, c in (('IN', ref_text, ref_x), ('OUT', out_text, real)):
        s = check_text(text, c)
        rep.setdefault('standard_reader', {})[tag] = {k: v for k, v in s.items() if k != 'discrepancy'}
        if not s['agree']:
            return 'NOT_PROVED', 'the standard reader (Qiskit) does not confirm our reading of %s: %s' % (tag, s['why'])
        disc[tag] = reader_disc(s)
        if disc[tag] is None:
            return 'NOT_PROVED', 'no rigorous bound for the difference between our reading and the standard ' \
                                 'reader\'s reading of %s (matrix check only)' % tag
    d_read = disc['IN'] + disc['OUT']
    if real.n != ref_x.n or real.measures != ref_x.measures:
        return 'NOT_PROVED', 'different number of qubits or different final measurements'
    n, p_ref_x = ref_x.prims()
    _, p_ref_s = ref_s.prims()
    twin, srec = snap_twin(real, ref_s, ulps)
    rep['twin'] = srec
    _, p_real = real.prims()
    _, p_twin = twin.prims()
    try:
        b_ref, _ = bound_pairs(strip_gph(p_ref_x), strip_gph(p_ref_s))
        b_out, terms = bound_pairs(strip_gph(p_real), strip_gph(p_twin))
    except TwinMismatch as e:
        return _skeleton(rep, ref_text, out_text, eps, d_read, budget, 'NOT_PROVED', 'no bound: %s' % e)
    r = _prove_ordered(rep, n, p_twin, p_ref_s, budget, eps)
    verdict, total = add_proof_bound(r, b_ref + b_out + d_read)
    rep['proof'] = {k: v for k, v in r.items() if k not in ('tried',)}
    rep['bound'] = dict(total=str(total), total_upper=fmt_up(total), reference_reading=fmt_up(b_ref),
                        out_vs_twin=fmt_up(b_out), reader_discrepancy=fmt_up(d_read),
                        twin_vs_in=fmt_up(Fraction(r.get('extra_bound', 0))), n_terms=len(terms))
    if r.get('verdict') == 'INTERNAL':
        rep['notes'].append('INTERNAL verdict of a prover (a bug, not a proof): %s' % r.get('why'))
    st, why = decide(verdict, total, eps)
    if st == 'NOT_PROVED':
        return _skeleton(rep, ref_text, out_text, eps, d_read, budget, st, why)
    return st, why


def _skeleton(rep, ref_text, out_text, eps, d_read, budget, st, why):
    """V21: the skeleton walk (qoptct.rot.skelwalk), tried only after every other prover failed.  It can only turn
    NOT_PROVED into PROVED-WITHIN-EPS (bound = walk bound on the Qiskit readings + reader discrepancy of both files, FIX5)
    or, with a rigorous LOWER bound of the distance > max(1e-6, eps), into REFUTED.  Never into PROVED."""
    from ..rot.skelwalk import WalkFail, read_gates, refute_lower, walk
    t = time.time()
    sk = rep['skeleton'] = dict(reader_discrepancy=fmt_up(d_read))
    try:
        n1, g1 = read_gates(ref_text)
        n2, g2 = read_gates(out_text)
        if n1 != n2:
            raise WalkFail('different number of qubits')
        # the walk goes on past eps only to report the needed eps (and to find a lower bound); above 0.1 it stops
        w = walk(n1, g1, g2, max(eps, Fraction(1, 10)), budget)
    except Exception as e:  # noqa: BLE001 -- WalkFail or anything else: no bound, the answer stays as it was
        if not isinstance(e, WalkFail):
            e = WalkFail('%s: %s' % (type(e).__name__, str(e)[:200]))
        sk['why'] = str(e)
        _stage(rep, 'skeleton', 'UNKNOWN', time.time() - t, str(e))
        return st, '%s | skeleton walk: %s' % (why, e)
    total = w['bound'] + d_read
    sk.update(total=str(total), total_upper=fmt_up(total), walk_bound=fmt_up(w['bound']), steps=w['steps'],
              lossy_steps=len(w['lossy']),
              lossy_first=[dict(kind=k, wires=list(p), float_cost=ef, in_gates=ia[:6], out_gates=ib[:6])
                           for k, p, ef, ia, ib in sorted(w['lossy'], key=lambda x: -x[2])[:20]])
    if total <= eps:
        _stage(rep, 'skeleton', 'PROVED_UP_TO_BOUND', time.time() - t, None)
        rep['bound'] = dict(total=str(total), total_upper=fmt_up(total), method='skeleton-walk',
                            walk_bound=fmt_up(w['bound']), reader_discrepancy=fmt_up(d_read),
                            old_bound=(rep.get('bound') or {}).get('total_upper'))
        rep['proof'] = dict(verdict='PROVED_UP_TO_BOUND', method='skeleton-walk', steps=w['steps'])
        return STATUS_EPS, None
    msg = 'skeleton walk: rigorous bound %s > eps (needed eps)' % fmt_up(total)
    _stage(rep, 'skeleton', 'BOUND_ABOVE_EPS', time.time() - t, msg)
    t = time.time()
    try:
        lo = refute_lower(n1, g1, g2, w['lossy'], budget / 2)
    except Exception as e:  # noqa: BLE001 -- no lower bound
        lo = None
        sk['lower_bound_error'] = '%s: %s' % (type(e).__name__, str(e)[:200])
    if lo is not None:
        low = lo['lower'] - d_read
        sk['lower_bound'] = dict(lower=fmt_low(low) if low > 0 else '0', input_bits=lo['input'], dropped_gates=lo['dropped'],
                                 d_in_inprime_lower=fmt_low(lo['d_in_inprime']), d_inprime_out_upper=fmt_up(lo['d_inprime_out']),
                                 reader_discrepancy=fmt_up(d_read), cut=list(lo.get('cut', (0, 0))))
        if low > max(Fraction(1, 10 ** 6), eps):
            _stage(rep, 'skeleton-lower', 'REFUTED', time.time() - t, None)
            cut = tuple(lo.get('cut', (0, 0)))
            rep['counterexample'] = dict(input_basis_state=lo['input'], distance_lower_bound=fmt_low(low),
                                         method='product-state lower bound minus skeleton-walk upper bound')
            if cut != (0, 0):
                # V22: the input is the input of the MIDDLE part after cutting the first cut[0] and the last cut[1]
                # gates, identical in IN and IN' (unitary invariance; qoptct.rot.lowerq)
                rep['counterexample'].update(common_prefix_gates_cut=cut[0], common_suffix_gates_cut=cut[1],
                                             method='product-state lower bound (with projections) on the middle part '
                                                    'minus skeleton-walk upper bound')
            return 'REFUTED', 'rigorous lower bound of the distance %s > max(1e-6, eps) (input |%s...>)' % (
                fmt_low(low), lo['input'][:16])
        _stage(rep, 'skeleton-lower', 'BELOW_THRESHOLD', time.time() - t, 'lower bound %s' % fmt_low(low))
        msg += '; rigorous lower bound %s' % (fmt_low(low) if low > 0 else '0')
    return st, '%s | %s' % (why, msg)


def fmt_low(x, digits=3):
    """decimal text <= x (x > 0)"""
    x = Fraction(x)
    s = '%.*e' % (digits - 1, float(x))
    v = Fraction(s)
    while v > x:
        m, e = s.split('e')
        m = Fraction(m) - Fraction(1, 10 ** (digits - 1))
        s = '%.*fe%s' % (digits - 1, float(m), e)
        v = Fraction(s)
    return s
