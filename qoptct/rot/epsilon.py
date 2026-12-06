# SPDX-License-Identifier: Apache-2.0
"""Status PROVED-WITHIN-EPS (DESIGN R1 4.4): an exact TWIN of the real circuit is PROVED equal to the reference, and
the real circuit differs from the twin by at most a RIGOROUS bound eps (operator norm, up to a global phase).

Bound (triangle inequality and unitary invariance of the operator norm):  for U = G_m ... G_1, V = G'_m ... G'_1,
    min_phi || U - e^{i phi} V ||  <=  sum_i  min_phi_i || G_i - e^{i phi_i} G'_i ||
(global phases commute with everything, so the per-gate phases multiply into one).  Per primitive:
    ph(qs, A) vs ph(qs, A'):  diagonal with entries 1 and e^{iA};  min_phi || . || = 2|sin((A-A')/4)| <= |A-A'|/2
                              (phase='exact': |e^{iA} - e^{iA'}| = 2|sin((A-A')/2)| <= |A-A'|)
    gph(A) vs gph(A'):        0 up to a global phase  (phase='exact': <= |A-A'|)
    h, x, cx, swap:           must be identical (0)
    a Clifford+T word vs ph(q, A):  qoptct.rot.zomega.word_distance_upper (exact word matrix, rigorous trace)
|A - A'| is bounded with qoptct.rot.rigorous (A - A' = r pi + s exactly; pi enclosed by 60-decimal rationals).
Every number is a Fraction; no floating point enters a bound.  Floats are used ONLY to choose a twin candidate
(snap_twin), which does not affect soundness: a bad choice gives a larger bound or a failed proof, never a wrong one.

What the "real" circuit is: the circuit as written in the file, with every decimal literal read as the IEEE double
it denotes (as Qiskit and every OpenQASM reader do) and `pi` as the real number pi; the standard-reader gate
(qoptct.stdgate) must confirm our reading of both files.
"""
import math
from fractions import Fraction

from .angle import Ang
from .rigorous import NotNumeric, ang_abs_upper, fmt_up

__all__ = ['TwinMismatch', 'bound_pairs', 'snap_twin', 'check_texts', 'STATUS_EPS']

STATUS_EPS = 'PROVED-WITHIN-EPS'


class TwinMismatch(ValueError):
    """The twin does not have the structure of the real circuit (no bound can be given)."""


def _numeric_part(A):
    return Ang({k: v for k, v in A.c.items() if k in ('pi', 'rad')})


def bound_pairs(real_prims, twin_prims, phase='global'):
    """-> (bound, terms): bound (Fraction) >= min_phi ||U_real - e^{i phi} U_twin|| (phase='global') or
    >= ||U_real - U_twin|| (phase='exact'); terms = [(primitive index, Fraction)] of the nonzero terms.
    TwinMismatch when the two lists differ in anything but numeric angle values."""
    if phase not in ('global', 'exact'):
        raise ValueError(phase)
    if len(real_prims) != len(twin_prims):
        raise TwinMismatch('different number of primitives (%d, %d)' % (len(real_prims), len(twin_prims)))
    total, terms = Fraction(0), []
    for i, (p, q) in enumerate(zip(real_prims, twin_prims)):
        if p[0] != q[0]:
            raise TwinMismatch('primitive %d: %s vs %s' % (i, p[0], q[0]))
        if p[0] in ('ph', 'gph'):
            if p[0] == 'ph' and tuple(p[1]) != tuple(q[1]):
                raise TwinMismatch('primitive %d: phase on different wires' % i)
            d = p[-1] - q[-1]
            if not d.c:
                continue
            try:
                # exp(i d) is 2 pi periodic: subtract 2 pi k (k from a float estimate; any integer k is exact)
                k = round(_numeric_part(d).value() / (2 * math.pi)) if set(d.c) <= {'pi', 'rad'} else 0
                m = ang_abs_upper(d - Ang.pi(2 * k))
            except NotNumeric as e:
                raise TwinMismatch('primitive %d: %s' % (i, e)) from None
            if p[0] == 'ph':
                t = m / 2 if phase == 'global' else m
            else:
                t = Fraction(0) if phase == 'global' else m
            if t:
                total += t
                terms.append((i, t))
        elif tuple(p) != tuple(q):
            raise TwinMismatch('primitive %d differs: %r vs %r' % (i, p, q))
    return total, terms


# ---------------------------------------------------------------------------------------------- twin of a foreign output
_Q = math.pi / 4


def _pool(ref):
    """Signed numeric angle forms of the reference circuit (not multiples of pi/4): [(residue mod pi/4, value, Ang)]"""
    seen = {}
    for _, _, angs in ref.gates:
        for a in angs:
            f = _numeric_part(a)
            if not f.c or f.mod(2).is_t_like() or f.mod(2).is_clifford() or f.is_zero_phase():
                continue
            for s in (f, -f):
                if s not in seen:
                    v = s.value()
                    seen[s] = (math.fmod(v, _Q) % _Q, v, s)
    ent = sorted(seen.values(), key=lambda t: t[0])
    return [t[0] for t in ent], ent


def _near(pk, res, w):
    """entries of the pool whose residue is within w of res (circularly mod pi/4)"""
    import bisect
    keys, pool = pk
    out = []
    for c in (res, res - _Q, res + _Q):
        i = bisect.bisect_left(keys, c - w)
        j = bisect.bisect_right(keys, c + w)
        out.extend(pool[i:j])
    return out


def snap_value(x, pool, ulps=64):
    """float x -> (exact Ang candidate, kind, float deviation) or None.  Candidates, in this order of preference:
    k pi/4;  +-a + k pi/4;  +-a +-b + k pi/4  (a, b numeric angle forms of the reference), the first kind that has a
    candidate within `ulps` units in the last place (of max(|x|, |a|+|b|, 1)); within a kind the nearest one."""
    def k_of(v):
        return round((x - v) / _Q)

    def dev(v, k):
        return abs((x - v) - k * _Q)

    def tol(*vs):
        return ulps * math.ulp(max(abs(x), sum(abs(v) for v in vs), 1.0))
    k = k_of(0.0)
    if dev(0.0, k) <= tol():
        return Ang.pi(Fraction(k, 4)), 'k*pi/4', dev(0.0, k)
    res = math.fmod(x, _Q) % _Q
    w = 1e-9
    best = None
    for _, v, f in _near(pool, res, w):
        k = k_of(v)
        d = dev(v, k)
        if d <= tol(v) and (best is None or d < best[2]):
            best = (f + Ang.pi(Fraction(k, 4)), '+-a + k*pi/4', d)
    if best:
        return best
    for _, v1, f1 in pool[1]:
        r2 = math.fmod(x - v1, _Q) % _Q
        for _, v2, f2 in _near(pool, r2, w):
            k = k_of(v1 + v2)
            d = abs((x - v1 - v2) - k * _Q)
            if d <= tol(v1, v2) and (best is None or d < best[2]):
                best = (f1 + f2 + Ang.pi(Fraction(k, 4)), '+-a +-b + k*pi/4', d)
    return best


def snap_twin(real, ref, ulps=64):
    """Exact twin of `real` (a qoptct.rot.qasm.Circ read with snap=False): every angle with a radian constant gets its
    numeric part replaced by the candidate of snap_value (reference = `ref`); parameters are kept.  The global phase
    of the twin is 0 (the status is up to a global phase).  -> (twin Circ, record dict)."""
    from .qasm import Circ
    pool = _pool(ref)
    gates, snapped, missed, kinds = [], [], 0, {}
    for gi, (name, qs, angs) in enumerate(real.gates):
        new = []
        for a in angs:
            if 'rad' not in a.c:
                new.append(a)
                continue
            num = _numeric_part(a)
            x = num.value()
            s = snap_value(x, pool, ulps)
            if s is None:
                missed += 1
                new.append(a)
                continue
            cand, kind, d = s
            kinds[kind] = kinds.get(kind, 0) + 1
            new.append(a - num + cand)
            if len(snapped) < 50:
                snapped.append(dict(gate=gi, value=repr(x), twin=repr(cand), float_dev=d))
        gates.append((name, qs, tuple(new)))
    twin = Circ(real.n, gates, Ang(), real.params, real.measures, real.ncl, real.rec)
    rec = dict(ulps=ulps, n_snapped=sum(kinds.values()), kinds=kinds, n_not_snapped=missed, first_snaps=snapped)
    return twin, rec


def prove_twin(n, twin_prims, ref_prims, budget=60.0, with_bound=True):
    """Exact proof (up to a global phase, for every value of every symbol) of TWIN == REF: the existing pipeline
    qoptct.rot.sympath.prove, then the Pauli-frame normal form (qoptct.rot.pauliframe; for rewritten H / CX
    skeletons, e.g. Qiskit O3).  -> dict(verdict, method, ...).  With with_bound, the frame prover may also answer
    PROVED_UP_TO_BOUND with a rigorous `extra_bound` (same Clifford frame and Pauli rotations, angles that differ
    numerically); the caller must add extra_bound to its eps bound."""
    from .pauliframe import prove_frame
    from .sympath import prove
    r = prove(n, twin_prims, ref_prims, budget)
    if r['verdict'] == 'PROVED':
        return r
    f = prove_frame(n, twin_prims, ref_prims, with_bound=with_bound)
    if f['verdict'] in ('PROVED', 'PROVED_UP_TO_BOUND'):
        return f
    f['tried'] = list(r.get('tried') or []) + [('pauli-frame', f.get('why'))]
    f['verdict'] = r['verdict'] if r['verdict'] != 'PROVED' else 'UNKNOWN'
    return f


def reader_disc(std):
    """FIX5 (AUD5 H1): the exact discrepancy (Fraction, radians) between OUR exact reading of a file and the standard
    reader's (Qiskit float) reading, from the answer of qoptct.stdgate.check; it is a strict upper bound of the operator
    norm of the difference of the two unitaries (up to a global phase).  None: no rigorous bound exists."""
    d = std.get('discrepancy')
    return None if d is None else Fraction(d)


def upper_float(x):
    """Fraction >= 0 -> a float that is >= x (rounded up), for the reports."""
    f = float(x)
    return f if Fraction(f) >= x else math.nextafter(f, math.inf)


def strip_gph(prims):
    return [p for p in prims if p[0] != 'gph']


def to_fraction(eps):
    """eps given as text ('1e-14'), int, Fraction: exact.  A float is taken at its exact binary value."""
    e = Fraction(str(eps)) if isinstance(eps, str) else Fraction(eps)
    if e <= 0:
        raise ValueError('eps must be > 0')
    return e


def add_proof_bound(proof, total):
    """total + the extra bound of a PROVED_UP_TO_BOUND proof -> (verdict for decide, total)"""
    if proof.get('verdict') == 'PROVED_UP_TO_BOUND':
        return 'PROVED', total + Fraction(proof['extra_bound'])
    return proof.get('verdict'), total


def decide(proof_verdict, total, eps):
    """The one place where the status is decided.  -> (status, why).  proof_verdict must be 'PROVED' for an exact
    proof of the twin (after add_proof_bound for PROVED_UP_TO_BOUND)."""
    if proof_verdict != 'PROVED':
        return 'NOT_PROVED', 'the exact twin is not proved equal to the reference (%s)' % proof_verdict
    if total == 0:
        return 'PROVED', None
    if total <= eps:
        return STATUS_EPS, None
    return 'NOT_PROVED', 'the rigorous bound %s exceeds eps %s' % (fmt_up(total), fmt_up(eps))


def check_texts(ref_text, real_text, eps, budget=60.0, ulps=64):
    """`qoptct rot check REF REAL`: is the circuit REAL (for example the float output of another compiler) equal to
    REF up to a global phase, exactly (PROVED) or within a rigorous eps (PROVED-WITHIN-EPS)?  -> report dict.
    The exact discrepancy between our reading and the Qiskit reading of BOTH files is added too (FIX5: PROVED only when it is 0).
    Reference: read exactly (floats = doubles); its own float literals within 32 ulp of pi*p/2^k are read as that
    angle (the usual qoptct reading) and the cost of that reading is ADDED to the bound (term `reference_reading`)."""
    import time
    from .qasm import loads
    from .stdcheck import check_text
    t0 = time.time()
    eps = to_fraction(eps)
    rep = dict(eps=str(eps), up_to_global_phase=True, norm='operator norm, minimised over a global phase')
    ref_x = loads(ref_text, snap=False, terminal_measure='keep')
    ref_s = loads(ref_text, snap=True, terminal_measure='keep')
    real = loads(real_text, snap=False, terminal_measure='keep')
    rep.update(qubits=ref_x.n, gates_ref=len(ref_x.gates), gates_real=len(real.gates))
    disc = {}
    for tag, text, c in (('reference', ref_text, ref_x), ('real', real_text, real)):
        s = check_text(text, c)
        rep.setdefault('standard_reader', {})[tag] = s
        if not s['agree']:
            rep.update(status='NOT_PROVED', why='the standard reader (Qiskit) does not confirm our reading of the %s '
                       'file: %s' % (tag, s['why']), time=round(time.time() - t0, 3))
            return rep
        disc[tag] = reader_disc(s)
        if disc[tag] is None:
            rep.update(status='NOT_PROVED', why='no rigorous bound for the difference between our reading and the '
                       'standard reader\'s reading of the %s file (matrix check only)' % tag,
                       time=round(time.time() - t0, 3))
            return rep
        s['discrepancy'] = upper_float(disc[tag])
    d_read = disc['reference'] + disc['real']
    rep['reader_discrepancy'] = upper_float(d_read)
    if real.n != ref_x.n or real.measures != ref_x.measures:
        rep.update(status='NOT_PROVED', why='different number of qubits or different final measurements',
                   time=round(time.time() - t0, 3))
        return rep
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
        rep.update(status='NOT_PROVED', why='no bound: %s' % e, time=round(time.time() - t0, 3))
        return rep
    r = prove_twin(n, p_twin, p_ref_s, budget)
    verdict, total = add_proof_bound(r, b_ref + b_out + d_read)
    rep['proof'] = {k: v for k, v in r.items() if k != 'tried'}
    if r.get('tried'):
        rep['proof']['tried'] = [list(map(str, t)) for t in r['tried']]
    rep['bound'] = dict(total=str(total), total_upper=fmt_up(total), reference_reading=fmt_up(b_ref),
                        real_vs_twin=fmt_up(b_out), reader_discrepancy=fmt_up(d_read), twin_vs_reference=fmt_up(Fraction(r.get('extra_bound', 0))),
                        n_terms=len(terms))
    rep['status'], why = decide(verdict, total, eps)
    if why:
        rep['why'] = why
    rep['time'] = round(time.time() - t0, 3)
    return rep
