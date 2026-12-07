# SPDX-License-Identifier: Apache-2.0
"""Pauli-rotation resynthesis (R7): change the H / CX skeleton of a circuit.

    U = e^{ig} C R_m ... R_1,   R_j = exp(-i theta_j P_j)        (qoptct.rot.pauliframe normal form)

1. the normal form merges rotations about the same Pauli across commuting ones and moves Clifford angles into C;
2. the rotation list is synthesised as a Pauli network V = K R_m ... R_1 (Rustiq via Qiskit, order kept up to
   commutation, final Clifford K left free) -- angles are placeholders (markers) and are replaced by the EXACT angles;
3. a Clifford D = C K^dag is appended (Qiskit Clifford synthesis, smallest CX of several methods).
Nothing here is trusted: `qoptct rot pauli` proves the WRITTEN result against the input with the exact Pauli-frame
normal form (qoptct.rot.pauliframe.prove_frame, verdict PROVED only) and writes the input back otherwise.
"""
from fractions import Fraction

from .angle import Ang
from .circuit import expand
from .pauliframe import _positive, _split, conj_rot, frame_of, sign_of

__all__ = ['network', 'resynth', 'frame_tableau', 'SynthFailed']

ROT = ('rz', 'rx', 'ry')


class SynthFailed(RuntimeError):
    pass


_NET = {}


def _canon(F, rots, max_rounds=10000):
    """Same algorithm and same result as qoptct.rot.pauliframe._canon with snap_tol=None (tested for equality in
    tests/test_rot_pauli_speed.py); only the commutation test is faster (int.bit_count).  Used for SYNTHESIS only: the
    prover (pauliframe.prove_frame) keeps its own, untouched code."""
    rots = list(rots)
    for _ in range(max_rounds):
        L = []
        for P, th in rots:
            j = len(L) - 1
            px, pz = P[0], P[1]
            while j >= 0:
                Q = L[j][0]
                if Q == P:
                    L[j] = (P, L[j][1] + th)
                    break
                if ((Q[0] & pz).bit_count() + (Q[1] & px).bit_count()) & 1:
                    j = -1
                    break
                j -= 1
            if j < 0:
                L.append((P, th))
        changed = len(L) != len(rots)
        for i, (P, th) in enumerate(L):
            k, rest = _split(th)
            if k or rest != th:
                f = (lambda Q, P=P, k=k: conj_rot(Q, P, k))
                later = [_positive(f(Q), u) for Q, u in L[i + 1:]]
                F.post(f)
                L = L[:i] + ([(P, rest)] if rest.c else []) + later
                changed = True
                break
            if not th.c:
                L = L[:i] + L[i + 1:]
                changed = True
                break
        rots = L
        if not changed:
            return rots, 0
    return None, 0


def network(n, prims, split=True):
    """Memoised `_network` (the normal form of the same primitives is asked for by every variant and round; at 30
    qubits it costs seconds).  A fresh Frame is built on every call, so callers may mutate it."""
    from .pauliframe import Frame
    key = (n, tuple(prims), split)
    if key not in _NET:
        if len(_NET) >= 64:
            _NET.clear()
        F, rots = _network(n, prims, split)
        _NET[key] = (list(F.X), list(F.Z), list(rots))
    X, Z, rots = _NET[key]
    F = Frame(n)
    F.X, F.Z = list(X), list(Z)
    return F, list(rots)


def _network(n, prims, split=True):
    """-> (Frame F, [(P, theta)]) : U = e^{ig} C R_m ... R_1 (rotations in time order), or raise SynthFailed.
    split=True: the canonical normal form (every angle theta = k pi/4 + rest, the Clifford part moved into C).
    split=False: only rotations whose angle is exactly a multiple of pi/4 (h, s, sdg, sx, ... from the gate
    expansions) are moved into C; other angles are kept whole (fewer Clifford conjugations -> lower Pauli weights).
    Both are exact rewritings of the same operator; the proof of the final circuit does not depend on the choice."""
    from .pauliframe import _positive, commute, conj_rot
    F, rots = frame_of(n, prims)
    if split:
        rots, _ = _canon(F, rots)
        if rots is None:
            raise SynthFailed('normal form not reached')
        return F, rots
    rots = list(rots)
    out = []
    i = 0
    while i < len(rots):
        P, th = rots[i]
        if th.only_pi() and (th.pi_coef() * 4).denominator == 1:
            k = int(th.pi_coef() * 4) % 4
            f = (lambda Q, P=P, k=k: conj_rot(Q, P, k))
            rots[i + 1:] = [_positive(f(Q), u) for Q, u in rots[i + 1:]]
            F.post(f)
        elif th.c:
            for j in range(len(out) - 1, -1, -1):           # merge with an equal Pauli across commuting ones
                if out[j][0] == P:
                    out[j] = (P, out[j][1] + th)
                    break
                if not commute(out[j][0], P):
                    out.append((P, th))
                    break
            else:
                out.append((P, th))
        i += 1
    return F, [r for r in out if r[1].c]


def _label(n, P):
    """Hermitian positive Pauli (x, z, e) -> (label, qubits) in Qiskit's sparse format (label[k] acts on qubits[k])."""
    x, z = P[0], P[1]
    lab, qs = [], []
    for q in range(n):
        a, b = (x >> q) & 1, (z >> q) & 1
        if a or b:
            lab.append('Y' if a and b else ('X' if a else 'Z'))
            qs.append(q)
    return ''.join(lab), qs


def frame_tableau(F):
    """Frame of C (map P -> C^dag P C) -> qiskit Clifford of C.  Qiskit's tableau of an operator G holds G P G^dag
    (rows: images of X_q, then of Z_q; a row is a sign times a tensor product of I, X, Y, Z); for G = C^dag that is
    exactly the frame.  Our Hermitian (x, z, e) = sign * i^|x&z| X^x Z^z = sign * (tensor of I, X, Y, Z)."""
    import numpy as np
    from qiskit.quantum_info import Clifford
    n = F.n
    tab = np.zeros((2 * n, 2 * n + 1), dtype=bool)
    for r, P in enumerate(list(F.X) + list(F.Z)):
        for q in range(n):
            tab[r, q] = bool((P[0] >> q) & 1)
            tab[r, n + q] = bool((P[1] >> q) & 1)
        tab[r, 2 * n] = sign_of(P) < 0
    return Clifford(tab, validate=True).adjoint()


_PM = []


def _clifford_pm():
    """The pass manager `transpile(..., basis_gates=h s sdg x z cx, optimization_level=1)` would build, built once
    (building it per call cost ~75 % of the run time; the passes and the result are the same)."""
    if not _PM:
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        _PM.append(generate_preset_pass_manager(optimization_level=1, basis_gates=['h', 's', 'sdg', 'x', 'z', 'cx']))
    return _PM[0]


def _clifford_circuit(cl, methods=('greedy', 'ag', 'layers')):
    """Clifford -> circuit with the fewest CX among several Qiskit syntheses (gates h s sdg x y z sx sxdg cx cz swap)."""
    from qiskit import transpile
    from qiskit.synthesis import synth_clifford_ag, synth_clifford_greedy, synth_clifford_layers
    fn = dict(greedy=synth_clifford_greedy, ag=synth_clifford_ag, layers=synth_clifford_layers)
    best = None
    for m in methods:
        qc = fn[m](cl)
        qc = _clifford_pm().run(qc)
        c = qc.count_ops().get('cx', 0)
        if best is None or c < best[0]:
            best = (c, qc)
    return best[1]


def _gates_to_prims(qc, exact=None):
    """Qiskit circuit -> prims.  Rotations rz/rx/ry: exact(i, a) -> Ang (the exact angle of the rotation gate) or
    dropped when exact is None (the Clifford skeleton).  Other gates: Clifford, expanded exactly."""
    out = []
    for ins in qc.data:
        name = ins.operation.name
        qs = tuple(qc.find_bit(q).index for q in ins.qubits)
        if name in ROT:
            if exact is not None:
                out += expand(name, qs, [exact(float(ins.operation.params[0]))])
            continue
        if name in ('barrier', 'global_phase'):
            continue
        if ins.operation.params:
            raise SynthFailed('unexpected parametrised gate %s' % name)
        out += expand(name, qs, [])
    return out


def resynth(n, prims, optimize_count=True, order='time', split=True, free_order=False):
    """-> prims of D V (see module doc).  order: 'time' (rotations as the normal form lists them) or 'lex' (the
    canonical linear extension); both are orders of the same commutation trace.  Raises SynthFailed."""
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Clifford
    from qiskit.synthesis import synth_pauli_network_rustiq
    from .pauliframe import _lex
    F, rots = network(n, prims, split)
    if order == 'lex':
        rots = _lex(rots)
    m = len(rots)
    if free_order:                                  # D1: Rustiq may reorder, valid only when all rotations commute
        from .pauliframe import commute
        if m > 400 or any(not commute(rots[i][0], rots[j][0]) for i in range(m) for j in range(i)):
            raise SynthFailed('rotations do not all commute')
    delta = 0.5 / (m + 1)
    net = []
    for i, (P, th) in enumerate(rots):
        lab, qs = _label(n, P)
        if not qs:
            raise SynthFailed('identity Pauli in the normal form')
        net.append((lab, qs, (i + 1) * delta))
    if net:
        V = synth_pauli_network_rustiq(n, net, optimize_count=optimize_count, preserve_order=not free_order,
                                       upto_clifford=True)
    else:
        V = QuantumCircuit(n)
    used = [0] * m

    def exact(a):
        k = round(abs(a) / delta)
        if not 1 <= k <= m or abs(abs(a) - k * delta) > 1e-9 * delta:
            raise SynthFailed('rotation angle %r is not a marker' % a)
        used[k - 1] += 1
        th = rots[k - 1][1]
        return th.scale(2 if a > 0 else -2)       # rz(a) = exp(-i a/2 Z), marker a <-> exp(-i theta P), a = 2 theta
    out = _gates_to_prims(V, exact)
    if any(u != 1 for u in used):
        raise SynthFailed('a rotation is missing or repeated in the synthesised network')
    skel = QuantumCircuit(n)
    for ins in V.data:
        if ins.operation.name not in ROT:
            skel.append(ins)
    K = Clifford(skel)
    D = K.adjoint().compose(frame_tableau(F))          # operator C K^dag (K^dag first)
    out += _gates_to_prims(_clifford_circuit(D))
    return out


def best_resynth(n, prims, post=None, key=None):
    """Try the variants; -> (prims with the smallest key (default: fewest CX), list of (variant, CX or error)).  post(n, prims)
    -> prims is an optional clean-up (e.g. qoptct.rot.opt.optimize_prims).  key(n, prims) -> sortable (D1: objective).
    Raises SynthFailed when no variant worked."""
    from .opt import cx_cost
    kf = key or (lambda n_, p: cx_cost(p))
    best, log = None, []
    # work unit: one rotation sent through the four variants of Rustiq + Clifford synthesis (+1 per call)
    nr = sum(1 for p in prims if p[0] == 'ph' and not p[2].is_clifford())
    if _WORK[2] is not None and nr > _WORK[2]:
        raise SynthFailed('window of %d rotations is above the budget limit %d' % (nr, _WORK[2]))
    _WORK[0] += 1 + nr
    for fo in ((False, True) if key else (False,)):
        for oc in (True, False):
            for split in (True, False):
                order = 'time'
                try:
                    cand = resynth(n, prims, optimize_count=oc, order=order, split=split, free_order=fo)
                    if post is not None:
                        cand = post(n, cand)
                except SynthFailed as e:
                    log.append(((oc, split, fo), 'failed: %s' % e))
                    continue
                c = kf(n, cand)
                log.append(((oc, split, fo), c))
                if best is None or c < kf(n, best):
                    best = cand
    if best is None:
        raise SynthFailed('no variant: %s' % log)
    return best, log


def _windows(prims, k, first=None):
    """Cut the primitive list into consecutive windows with k non-Clifford phases each (the first has `first`, the
    last may have fewer)."""
    wins, cur, r = [], [], 0
    lim = first or k
    for p in prims:
        cur.append(p)
        if p[0] == 'ph' and not p[2].is_clifford():
            r += 1
            if r == lim:
                wins.append(cur)
                cur, r, lim = [], 0, k
    if cur:
        wins.append(cur)
    return wins


_WIN_CACHE = {}
_WORK = [0, None, None]          # [resyntheses done, limit or None]: a budget counted in work, not seconds (reproducible)


def clear_cache():
    _WIN_CACHE.clear()
    _NET.clear()


def set_work_limit(limit, max_window=None):
    """Start a new work count; limit = maximal work (rotations resynthesised; None: unlimited); max_window = a window
    with more rotations is not resynthesised at all (Rustiq / normal form cost grows steeply: grover_10, 2465 rotations,
    did not finish in 14 minutes)."""
    _WORK[0], _WORK[1], _WORK[2] = 0, limit, max_window


def work_exhausted():
    return _WORK[1] is not None and _WORK[0] >= _WORK[1]


def windowed(n, prims, k, post=None, first=None, key=None):
    """Resynthesise each window of k rotations separately; a window is replaced only if its resynthesis (after post)
    has strictly fewer CX.  -> (prims, number of replaced windows)."""
    from .opt import cx_cost
    kf = key or (lambda n_, p: cx_cost(p))
    out, rep = [], 0
    for w in _windows(prims, k, first):
        cw = kf(n, w)
        if key is None and cx_cost(w) == 0:      # nothing can have strictly fewer CX
            out += w
            continue
        ck = (n, tuple(w), id(post), id(key))
        if ck not in _WIN_CACHE and work_exhausted():
            out += w
            continue
        if ck in _WIN_CACHE:             # same window, same clean-up: same (deterministic) answer
            cand = _WIN_CACHE[ck]
        else:
            try:
                cand, _ = best_resynth(n, w, post=post, key=key)
            except SynthFailed:
                cand = None
            _WIN_CACHE[ck] = cand
        if cand is not None and kf(n, cand) < cw:
            out += cand
            rep += 1
        else:
            out += w
    return out, rep


def pauli_optimize(n, prims, ks=(1, 2, 3, 4, 6, 8, 12, 16, 24, 32, None), post=None, final=None, log=None, key=None):
    """Best (fewest CX after `final`) of: final(prims) and windowed resynthesis with each window size k (None: whole
    circuit); `post` is the clean-up inside a window.  log (list) receives (k, CX, replaced windows)."""
    from .opt import cx_cost
    post_w, post = post, final
    kf = key or (lambda n_, p: cx_cost(p))
    best = post(n, prims) if post else list(prims)
    if log is not None:
        log.append(('none', cx_cost(best), 0))
    nrot = sum(1 for p in prims if p[0] == 'ph' and not p[2].is_clifford())
    for k in ks:
        if work_exhausted():
            break
        kk = k or max(nrot, 1)
        if k is not None and k >= nrot:
            continue
        for first in ((None, kk // 2) if kk >= 2 else (None,)):
            cand, rep = windowed(n, prims, kk, post_w, first, key)
            if post:
                cand = post(n, cand)
            if log is not None:
                log.append((k if first is None else '%s/%s' % (k, first), cx_cost(cand), rep))
            if kf(n, cand) < kf(n, best):
                best = cand
    return best


def pauli_optimize_rounds(n, prims, rounds=3, budget=120.0, **kw):
    """pauli_optimize repeated on its own result while the CX count drops (at most `rounds` times, time budget)."""
    import time
    from .opt import cx_cost
    t0 = time.time()
    kf = kw.get('key') or (lambda n_, p: cx_cost(p))
    cur = pauli_optimize(n, prims, **kw)
    for _ in range(rounds - 1):
        if time.time() - t0 > budget or work_exhausted():
            break
        nxt = pauli_optimize(n, cur, **kw)
        if kf(n, nxt) >= kf(n, cur):
            break
        cur = nxt
    return cur
