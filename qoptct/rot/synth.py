# SPDX-License-Identifier: Apache-2.0
"""`qoptct rot synth`: every arbitrary rotation -> a Clifford+T word, with a rigorous bound on the total error.

Pipeline (synth_text):
  1. read the input (floats within 32 ulp of pi*p/2^k read as that angle; the cost of that reading, bounded exactly,
     is part of the error budget), refuse parameters;
  2. phase folding (qoptct.rot.fold; optional), then every phase that is not a multiple of pi/4 is replaced by a
     Clifford+T word on its wire (multi-wire phases keep their CX ladder), multiples of pi/4 by exact s/t/z gates;
  3. words come from Ross-Selinger gridsynth (Qiskit `gridsynth_rz`; asked for e, then e/4, e/16, e/64 until OUR
     rigorous bound of the word is <= e) with the per-rotation budget
     e = (eps - reading cost) / N  (N rotations; sum of the N bounds <= eps.  The equal split is also the best one
     for the T count: T(e_i) ~ 3 log2(1/e_i) is convex, so with sum e_i fixed the sum of T is smallest at equal
     e_i (Jensen); the rigorous total is checked anyway);
  4. INDEPENDENT check (verify_synth) of the written text with the certificate (segment -> target angle):
     exact word matrices (qoptct.rot.zomega), rigorous distance per word, exact twin (each word replaced by the exact
     phase it approximates) PROVED equal to the input by qoptct.rot.sympath.prove, total <= eps.
The certificate is not trusted: a wrong certificate makes the proof or the bound fail, never a wrong status.
"""
from fractions import Fraction

from .angle import Ang
from .epsilon import (STATUS_EPS, TwinMismatch, add_proof_bound, bound_pairs, decide, prove_twin, reader_disc,
                      strip_gph, to_fraction, upper_float)
from .rigorous import NotNumeric, fmt_up
from .zomega import WORD_GATES, BadWord, word_distance_upper

__all__ = ['synth_text', 'verify_synth', 'synth_word', 'T_GATES']

T_GATES = ('t', 'tdg')
_PI4 = {0: [], 1: ['t'], 2: ['s'], 3: ['s', 't'], 4: ['z'], 5: ['z', 't'], 6: ['sdg'], 7: ['tdg']}
ALLOWED_OUT = set(WORD_GATES) | {'cx', 'swap', 'cz'}


def is_pi4(A):
    return set(A.c) <= {'pi'} and (A.pi_coef() * 4).denominator == 1


def pi4_gates(A):
    """exact gates of diag(1, e^{iA}) for A = k pi/4"""
    return list(_PI4[int(A.pi_coef() * 4) % 8])


def synth_word(A, e, tries=4):
    """Clifford+T word (gate names, time order) with word_distance_upper(word, A) <= e (checked here; checked again
    by verify_synth).  -> (word, bound) or raises ValueError."""
    import math
    from qiskit.synthesis import gridsynth_rz
    x = math.remainder(A.value(), 2 * math.pi)       # only the request; the bound is against the exact A
    req = float(e) * (1 - 1e-6)       # first ask for the budget itself (our bound decides), then smaller
    for _ in range(tries):
        qc = gridsynth_rz(x, req)
        word = [ins.operation.name for ins in qc.data]
        b = word_distance_upper(word, A)
        if b <= e:
            return word, b
        req /= 4
    raise ValueError('gridsynth did not reach the budget %s for angle %r' % (fmt_up(e), A))


def _cert_json(cert):
    return [[s, e, q, {k: str(v) for k, v in A.c.items()}] for s, e, q, A in cert]


def cert_from_json(js):
    return [(int(s), int(e), int(q), Ang({k: Fraction(v) for k, v in d.items()})) for s, e, q, d in js]


def verify_synth(in_text, out_text, cert, eps, budget=60.0):
    """Independent check of a synthesised circuit.  cert: [(start, end, qubit, exact angle A)]: gates[start:end] of
    the OUTPUT (as read back from out_text) form a one-qubit Clifford+T word on `qubit` that approximates
    diag(1, e^{iA}).  -> report dict with status PROVED / PROVED-WITHIN-EPS / NOT_PROVED (never trusts the cert)."""
    import time
    from .qasm import Circ, loads
    from .stdcheck import check_text
    t0 = time.time()
    eps = to_fraction(eps)
    rep = dict(eps=str(eps), up_to_global_phase=True, norm='operator norm, minimised over a global phase')

    def fail(why):
        rep.update(status='NOT_PROVED', why=why, time=round(time.time() - t0, 3))
        return rep
    in_x = loads(in_text, snap=False, terminal_measure='keep')
    in_s = loads(in_text, snap=True, terminal_measure='keep')
    out = loads(out_text, snap=False, terminal_measure='keep')
    d_read = Fraction(0)
    for tag, text, c in (('input', in_text, in_x), ('output', out_text, out)):
        s = check_text(text, c)
        rep.setdefault('standard_reader', {})[tag] = s
        if not s['agree']:
            return fail('the standard reader (Qiskit) does not confirm our reading of the %s: %s' % (tag, s['why']))
        d = reader_disc(s)
        if d is None:
            return fail('no rigorous bound for the difference between our reading and the standard reader\'s reading '
                        'of the %s (matrix check only)' % tag)
        s['discrepancy'] = upper_float(d)
        d_read += d
    rep['reader_discrepancy'] = upper_float(d_read)
    if out.n != in_x.n or out.measures != in_x.measures:
        return fail('different number of qubits or different final measurements')
    for name, qs, angs in out.gates:
        if angs or name not in ALLOWED_OUT:
            return fail('the output is not Clifford+T: gate %s%s' % (name, ' with an angle' if angs else ''))
    gates = list(out.gates)
    twin, last, total, terms = [], 0, Fraction(0), []
    for s, e, q, A in sorted(cert, key=lambda t: t[0]):
        if not (last <= s <= e <= len(gates)):
            return fail('certificate: bad or overlapping segment %r' % ((s, e),))
        word = []
        for name, qs, _ in gates[s:e]:
            if tuple(qs) != (q,) or name not in WORD_GATES:
                return fail('certificate: segment %r is not a one-qubit word on qubit %d' % ((s, e), q))
            word.append(name)
        try:
            b = word_distance_upper(word, A)
        except (NotNumeric, BadWord) as ex:
            return fail('certificate: %s' % ex)
        total += b
        terms.append(b)
        twin += gates[last:s] + [('p', (q,), (A,))]
        last = e
    twin += gates[last:]
    tw = Circ(out.n, twin, Ang(), {}, out.measures, out.ncl)
    n, p_in_s = in_s.prims()
    _, p_in_x = in_x.prims()
    try:
        b_in, _ = bound_pairs(strip_gph(p_in_x), strip_gph(p_in_s))
    except TwinMismatch as ex:
        return fail('no bound for the reading of the input: %s' % ex)
    total += b_in + d_read
    _, p_tw = tw.prims()
    r = prove_twin(n, p_tw, p_in_s, budget, with_bound=False)      # the synthesis twin must be EXACT
    verdict, total = add_proof_bound(r, total)
    rep['proof'] = {k: v for k, v in r.items() if k != 'tried'}
    if r.get('tried'):
        rep['proof']['tried'] = [list(map(str, t)) for t in r['tried']]
    rep['bound'] = dict(total=str(total), total_upper=fmt_up(total), input_reading=fmt_up(b_in), reader_discrepancy=fmt_up(d_read),
                        words=len(terms), largest_word=fmt_up(max(terms)) if terms else '0')
    rep['status'], why = decide(verdict, total, eps)
    if why:
        rep['why'] = why
    rep['time'] = round(time.time() - t0, 3)
    return rep


def synth_text(text, eps, fold_first=True, version_out=None, budget=60.0):
    """-> (out_text or None, report).  out_text is None when the result is not PROVED-WITHIN-EPS (or PROVED)."""
    import time
    from .fold import fold
    from .qasm import Circ, dumps, loads
    from .circuit import Unsupported
    t0 = time.time()
    eps = to_fraction(eps)
    c_s = loads(text, snap=True, terminal_measure='keep')
    c_x = loads(text, snap=False, terminal_measure='keep')
    if c_s.param_atoms() or c_s.params:
        raise Unsupported('the circuit has parameters: bind them before the synthesis')
    rep = dict(eps=str(eps), qubits=c_s.n, gates_in=len(c_s.gates), fold=fold_first)
    n, p_in = c_s.prims()
    _, p_x = c_x.prims()
    try:
        b_in, _ = bound_pairs(strip_gph(p_x), strip_gph(p_in))
    except TwinMismatch as ex:
        rep.update(status='NOT_PROVED', why='no bound for the reading of the input: %s' % ex)
        return None, rep
    from .stdcheck import check_text
    d_in = reader_disc(check_text(text, c_x))
    if d_in is None:
        rep.update(status='NOT_PROVED', why='no rigorous bound for the difference between our reading and the standard '
                   'reader\'s reading of the input')
        return None, rep
    b_in += d_in
    rep['reader_discrepancy_input'] = rep['reader_discrepancy'] = upper_float(d_in)
    prims = fold(n, p_in) if fold_first else p_in
    rot = [p for p in prims if p[0] == 'ph' and not is_pi4(p[2].mod(2))]
    N = len(rot)
    left = eps - b_in
    if left <= 0:
        rep.update(status='NOT_PROVED', why='the reading of the input alone costs %s > eps' % fmt_up(b_in))
        return None, rep
    per = left / N if N else left
    rep.update(rotations=N, per_rotation_budget=fmt_up(per), input_reading=fmt_up(b_in))
    gates, cert = [], []
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            gates.append((t, (p[1],), ()))
        elif t in ('cx', 'swap'):
            gates.append((t, (p[1], p[2]), ()))
        elif t == 'gph':
            continue
        elif t == 'ph':
            qs, A = p[1], p[2].mod(2)
            tq = qs[-1]
            for c in qs[:-1]:
                gates.append(('cx', (c, tq), ()))
            if is_pi4(A):
                gates += [(g, (tq,), ()) for g in pi4_gates(A)]
            else:
                try:
                    word, _ = synth_word(A, per)
                except ValueError as ex:        # the synthesiser could not reach the budget: no result
                    rep.update(status='NOT_PROVED', why=str(ex), time=round(time.time() - t0, 3))
                    return None, rep
                s = len(gates)
                gates += [(g, (tq,), ()) for g in word]
                cert.append((s, len(gates), tq, A))
            for c in reversed(qs[:-1]):
                gates.append(('cx', (c, tq), ()))
        else:
            raise ValueError(t)
    ver = version_out or c_s.rec['qasm_version']
    out = Circ(n, gates, Ang(), {}, c_s.measures, c_s.ncl)
    out_text = dumps(out, ver)
    v = verify_synth(text, out_text, cert, eps, budget)
    if v.get('reader_discrepancy') is not None:
        rep['reader_discrepancy'] = v['reader_discrepancy']
    rep.update(status=v['status'], verification=v, certificate=_cert_json(cert), gates_out=len(gates),
               t_count=sum(1 for g in gates if g[0] in T_GATES), bound=v.get('bound', {}),
               time=round(time.time() - t0, 3))
    if v.get('why'):
        rep['why'] = v['why']
    return (out_text if v['status'] in ('PROVED', STATUS_EPS) else None), rep
