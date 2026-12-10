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
    """The normal form of qoptct.rot.pauliframe._canon with snap_tol=None: the same list and the same frame (compared on
    thousands of random lists in tests/test_rot_s7_speed.py).  Used for SYNTHESIS only: the prover
    (pauliframe.prove_frame) keeps its own, untouched code.

    S7: pauliframe._canon repeats, until nothing changes, (M) the merge pass over the whole list and (S) ONE Clifford
    extraction / removal at the first rotation that needs it, with every later rotation conjugated -- about m rounds of an
    O(m * scan) pass (qaoa_50: 4.6e9 commutation tests).  Here the same rounds are made, in the same order, but every
    round only touches what the round can change:
      * the list keeps its places (a merged / removed rotation leaves a hole), so 'first' and 'later' mean the same;
      * stop[x] = the rotation at which the backward scan of x stopped (the nearest earlier one that does not commute
        with x; every rotation between commutes with x and is about another Pauli).  An extraction at i conjugates all
        rotations after i by one Clifford K, so relations between two rotations after i do not change, and a rotation
        that commutes with P_i is not changed at all.  Hence after the extraction the merge pass can only act on a
        rotation whose stop has just disappeared (i removed, or a rotation merged away); those are re-scanned from the
        place of the lost stop, in list order (a heap), exactly what the full pass would do with them;
      * only rotations that share a qubit with P_i can fail to commute with it: they are found by a qubit -> rotations
        index instead of a pass over the list;
      * an angle is split again only after it changed (merge or sign change).
    The round count of the original (events + the closing rounds) is kept, so 'gave up' (None) happens for the same input."""
    from heapq import heappop, heappush
    m = len(rots)
    PX, PZ, TH = [0] * m, [0] * m, [None] * m
    for j, (P, th) in enumerate(rots):
        if P[2] != (P[0] & P[1]).bit_count() % 4:          # not in the positive Hermitian form: use the reference code
            from .pauliframe import _canon as _ref
            r, _ = _ref(F, rots, max_rounds)
            return r, 0
        PX[j], PZ[j], TH[j] = P[0], P[1], th
    alive = [True] * m
    stop = [-1] * m
    deps = [None] * m             # deps[j]: rotations whose scan stopped at j (may hold outdated entries; checked on use)
    st = [False] * m              # st[j]: the angle of j was split and needs nothing
    col = {}                      # qubit -> set of live rotations whose Pauli acts on it

    def bits(v):
        while v:
            b = v & -v
            yield b.bit_length() - 1
            v ^= b

    def scan(x, q):
        """Backward scan of x from place q.  -> j when x merges into j (its angle is added there), else -1 (stop[x] set)."""
        px, pz = PX[x], PZ[x]
        j = q
        while j >= 0:
            if alive[j]:
                qx, qz = PX[j], PZ[j]
                if qx == px and qz == pz:
                    TH[j] = TH[j] + TH[x]
                    st[j] = False
                    return j
                if ((qx & pz).bit_count() + (qz & px).bit_count()) & 1:
                    stop[x] = j
                    if deps[j] is None:
                        deps[j] = [x]
                    else:
                        deps[j].append(x)
                    return -1
            j -= 1
        stop[x] = -1
        return -1

    def kill(x):
        alive[x] = False
        for q in bits(PX[x] | PZ[x]):
            col[q].discard(x)

    merged = False                # did the last merge pass merge anything?
    for x in range(m):            # round 1, pass M
        if scan(x, x - 1) >= 0:
            alive[x] = False
            merged = True
        else:
            for q in bits(PX[x] | PZ[x]):
                if q in col:
                    col[q].add(x)
                else:
                    col[q] = {x}
    events = 0
    ptr = 0                       # every live rotation before ptr has st = True
    while True:
        i = ptr
        k = rest = None
        while i < m:              # pass S: the first rotation that needs an extraction or is zero
            if alive[i] and not st[i]:
                th = TH[i]
                k, rest = _split(th)
                if k or rest != th or not th.c:
                    break
                st[i] = True
            i += 1
        if i >= m:
            break
        events += 1
        if events >= max_rounds:
            return None, 0
        ptr = i
        lost = None
        th = TH[i]
        if k or rest != th:
            P = (PX[i], PZ[i], (PX[i] & PZ[i]).bit_count() % 4)
            F.post(lambda Q, P=P, k=k: conj_rot(Q, P, k))
            if k % 4:
                cand = set()
                for q in bits(P[0] | P[1]):
                    cand |= col[q]
                for s in cand:
                    if s <= i:
                        continue
                    Q = (PX[s], PZ[s], (PX[s] & PZ[s]).bit_count() % 4)
                    Q2, th2 = _positive(conj_rot(Q, P, k), TH[s])
                    if th2 is not TH[s]:
                        TH[s] = th2
                        st[s] = False
                    if Q2[0] != Q[0] or Q2[1] != Q[1]:
                        old, new = Q[0] | Q[1], Q2[0] | Q2[1]
                        for q in bits(old & ~new):
                            col[q].discard(s)
                        for q in bits(new & ~old):
                            if q in col:
                                col[q].add(s)
                            else:
                                col[q] = {s}
                        PX[s], PZ[s] = Q2[0], Q2[1]
            if rest.c:
                TH[i] = rest
                st[i] = False
            else:
                kill(i)
                lost = i
        else:                     # a zero rotation is dropped (nothing is conjugated)
            kill(i)
            lost = i
        merged = False
        if lost is not None and deps[lost]:            # pass M of the next round, restricted to what can change
            heap = []
            for x in deps[lost]:
                if alive[x] and stop[x] == lost:
                    heappush(heap, x)
            while heap:
                x = heappop(heap)
                d = stop[x]
                if not alive[x] or d < 0 or alive[d]:  # an outdated or repeated entry
                    continue
                t = scan(x, d - 1)
                if t >= 0:
                    kill(x)
                    merged = True
                    if t < ptr:
                        ptr = t
                    if deps[x]:
                        for y in deps[x]:
                            if alive[y] and stop[y] == x:
                                heappush(heap, y)
    if events + 1 + (1 if merged else 0) > max_rounds:
        return None, 0
    return [((PX[j], PZ[j], (PX[j] & PZ[j]).bit_count() % 4), TH[j]) for j in range(m) if alive[j]], 0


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


def _frame_tableau_dag(F):
    """Frame of C (map P -> C^dag P C) -> qiskit Clifford of C^dag.  Qiskit's tableau of an operator G holds G P G^dag
    (rows: images of X_q, then of Z_q; a row is a sign times a tensor product of I, X, Y, Z); for G = C^dag that is
    exactly the frame.  Our Hermitian (x, z, e) = sign * i^|x&z| X^x Z^z = sign * (tensor of I, X, Y, Z)."""
    import numpy as np
    from qiskit.quantum_info import Clifford
    n = F.n
    nb = (n + 7) // 8
    tab = np.zeros((2 * n, 2 * n + 1), dtype=bool)
    for r, P in enumerate(list(F.X) + list(F.Z)):
        # S7: the bits of the two masks are unpacked by numpy (same table as the former bit-by-bit loop)
        tab[r, :n] = np.unpackbits(np.frombuffer(P[0].to_bytes(nb, 'little'), dtype=np.uint8), bitorder='little')[:n]
        tab[r, n:2 * n] = np.unpackbits(np.frombuffer(P[1].to_bytes(nb, 'little'), dtype=np.uint8), bitorder='little')[:n]
        tab[r, 2 * n] = sign_of(P) < 0
    return Clifford(tab, validate=True)


def frame_tableau(F):
    """Frame of C (map P -> C^dag P C) -> qiskit Clifford of C (see _frame_tableau_dag)."""
    return _frame_tableau_dag(F).adjoint()


_PM = []


def _clifford_pm():
    """The pass manager `transpile(..., basis_gates=h s sdg x z cx, optimization_level=1)` would build, built once
    (building it per call cost ~75 % of the run time; the passes and the result are the same)."""
    if not _PM:
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        _PM.append(generate_preset_pass_manager(optimization_level=1, basis_gates=['h', 's', 'sdg', 'x', 'z', 'cx']))
    return _PM[0]


_CLIFF = {}


def _clifford_circuit(cl, methods=('greedy', 'ag', 'layers')):
    """Memoised `_clifford_circuit_raw` (S7): the synthesis is a deterministic function of the tableau, and the same
    Clifford (very often a trivial one) is asked for again and again by the window search -- about 3/4 of the calls
    on qaoa_10.  The key is the whole tableau (bits and signs); the stored circuit is never modified by the callers."""
    key = (cl.num_qubits, cl.tableau.tobytes(), tuple(methods))
    qc = _CLIFF.get(key)
    if qc is None:
        if len(_CLIFF) >= 20000:
            _CLIFF.clear()
        qc = _CLIFF[key] = _clifford_circuit_raw(cl, methods)
    return qc


def _clifford_circuit_raw(cl, methods=('greedy', 'ag', 'layers')):
    """Clifford -> circuit with the fewest CX among several Qiskit syntheses (gates h s sdg x y z sx sxdg cx cz swap)."""
    from qiskit import transpile
    from qiskit.synthesis import synth_clifford_ag, synth_clifford_greedy, synth_clifford_layers
    fn = dict(greedy=synth_clifford_greedy, ag=synth_clifford_ag, layers=synth_clifford_layers)
    best = None
    lb = _cx_lower(cl)
    for m in methods:
        qc = fn[m](cl)
        qc = _clifford_pm().run(qc)
        c = qc.count_ops().get('cx', 0)
        if best is None or c < best[0]:
            best = (c, qc)
        if best[0] <= lb:          # S7: no later method can have strictly fewer CX, so the answer is already final
            break
    return best[1]


def _cx_lower(cl):
    """A lower bound for the number of CX of ANY circuit over (one-qubit gates, cx) of the Clifford.  Join q and j when
    the image of X_q or Z_q touches qubit j (j != q).  In a circuit the image of a generator of q stays inside the set of
    qubits connected to q by its two-qubit gates, so every class of s joined qubits lies inside one connected piece of the
    circuit, and a connected piece on t qubits has at least t - 1 two-qubit gates:  #CX >= sum over classes (s - 1)."""
    import numpy as np
    n = cl.num_qubits
    t = cl.tableau
    a = t[:n, :n] | t[:n, n:2 * n] | t[n:, :n] | t[n:, n:2 * n]      # a[q, j]: the image of X_q or of Z_q touches qubit j
    par = list(range(n))

    def find(v):
        while par[v] != v:
            par[v] = par[par[v]]
            v = par[v]
        return v
    lb = 0
    for q, j in zip(*np.nonzero(a)):
        rq, rj = find(int(q)), find(int(j))
        if rq != rj:
            par[rq] = rj
            lb += 1                     # each union lowers the number of classes by one: total = n - #classes
    return lb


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


_RES = {}
_POST = {}


def resynth(n, prims, optimize_count=True, order='time', split=True, free_order=False):
    """Memoised `_resynth` (S7): the search asks for the same window with the same variant under several keys, starts
    and rounds (a third of the calls on qaoa_10); the synthesis is deterministic, so the stored answer (or the stored
    failure) is the answer.  A copy is returned.  Raises SynthFailed."""
    key = (n, tuple(prims), optimize_count, order, split, free_order)
    r = _RES.get(key)
    if r is None:
        if len(_RES) >= 20000:
            _RES.clear()
        try:
            r = (True, _resynth(n, prims, optimize_count, order, split, free_order))
        except SynthFailed as e:
            r = (False, e.args)
        _RES[key] = r
    if not r[0]:
        raise SynthFailed(*r[1])
    return list(r[1])


LOCAL = True            # tests switch it off to compare with the whole-register synthesis


def _support(prims):
    """Sorted list of the wires touched by the primitives."""
    ws = set()
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            ws.add(p[1])
        elif t in ('cx', 'swap'):
            ws.add(p[1])
            ws.add(p[2])
        elif t == 'ph':
            ws.update(p[1])
        elif t != 'gph':
            raise ValueError(t)
    return sorted(ws)


def _relabel(prims, f):
    """The same primitives with wire w renamed f[w] (f: dict or list)."""
    out = []
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            out.append((t, f[p[1]]))
        elif t in ('cx', 'swap'):
            out.append((t, f[p[1]], f[p[2]]))
        elif t == 'ph':
            out.append((t, tuple(f[w] for w in p[1]), p[2]))
        else:
            out.append(p)
    return out


def _resynth(n, prims, optimize_count=True, order='time', split=True, free_order=False):
    """-> prims of D V (see module doc).  Raises SynthFailed.
    S7: a window that touches m < n wires gets its normal form, its Rustiq network V and the table of D as an m-qubit
    circuit (wires renumbered in increasing order; memoised, so the same window is found wherever it sits in the register)
    and both are written back onto the register: V by renaming the wires, D by putting its table into the identity table
    of n qubits.  D itself is then synthesised on the WHOLE register exactly as before (Qiskit's Clifford syntheses give
    other circuits when idle qubits are left out), so the result is the one the whole-register computation gives
    (compared window by window in tests/test_rot_s7_speed.py and work/S7/scripts/eqdump.py)."""
    ws = _support(prims) if LOCAL else ()
    if 0 < len(ws) < n:
        fw = {w: i for i, w in enumerate(ws)}
        small = _relabel(prims, fw)
        key = (len(ws), tuple(small), optimize_count, order, split, free_order)
        r = _CORE.get(key)
        if r is None:
            if len(_CORE) >= 20000:
                _CORE.clear()
            try:
                r = (True,) + _core(len(ws), small, optimize_count, order, split, free_order)
            except SynthFailed as e:
                r = (False, e.args)
            _CORE[key] = r
        if not r[0]:
            raise SynthFailed(*r[1])
        out, D = _relabel(r[1], ws), _embed(r[2], ws, n)
    else:
        out, D = _core(n, prims, optimize_count, order, split, free_order)
    return out + _gates_to_prims(_clifford_circuit(D))


_CORE = {}


def _embed(cl, ws, n):
    """m-qubit Clifford on the wires ws (increasing) of an n-qubit register, identity elsewhere.  A table row is a sign times
    a tensor product of I, X, Y, Z, so the row of X_ws[i] / Z_ws[i] is the m-qubit row with its letters moved to ws."""
    import numpy as np
    from qiskit.quantum_info import Clifford
    m = len(ws)
    t = cl.tableau
    full = np.zeros((2 * n, 2 * n + 1), dtype=bool)
    idx = np.arange(2 * n)
    full[idx, idx] = True
    w = np.array(ws)
    rows = np.concatenate([w, n + w])
    cols = np.concatenate([w, n + w])
    full[np.ix_(rows, cols)] = t[:, :2 * m]
    full[rows, 2 * n] = t[:, 2 * m]
    return Clifford(full, validate=False, copy=False)


def _core(n, prims, optimize_count=True, order='time', split=True, free_order=False):
    """-> (prims of V, Clifford D): the result is D V (see module doc).  order: 'time' (rotations as the normal form lists them) or 'lex' (the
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
    # operator D = C K^dag (K^dag first).  S7: D^dag = K C^dag is composed from the frame's own table (which IS C^dag) and
    # inverted once, instead of inverting K and C^dag separately and composing; the same Clifford, hence the same table
    D = _frame_tableau_dag(F).compose(K).adjoint()
    return out, D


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
    tp = tuple(prims)
    kbest = None
    for fo in ((False, True) if key else (False,)):
        for oc in (True, False):
            for split in (True, False):
                order = 'time'
                try:
                    # S7: the cleaned-up variant is memoised (the same window is asked for under several keys; the
                    # variants do not depend on the key).  The entry keeps `post` itself, so an id() can never be
                    # mistaken for another function's.
                    pk = (n, tp, oc, split, fo, id(post))
                    hit = _POST.get(pk)
                    if hit is not None and hit[0] is post:
                        if hit[1] is None:
                            raise SynthFailed(*hit[2])
                        cand = list(hit[1])
                    else:
                        if len(_POST) >= 20000:
                            _POST.clear()
                        try:
                            cand = resynth(n, prims, optimize_count=oc, order=order, split=split, free_order=fo)
                            if post is not None:
                                cand = post(n, cand)
                        except SynthFailed as e:
                            _POST[pk] = (post, None, e.args)
                            raise
                        _POST[pk] = (post, list(cand))
                except SynthFailed as e:
                    log.append(((oc, split, fo), 'failed: %s' % e))
                    continue
                c = kf(n, cand)
                log.append(((oc, split, fo), c))
                if best is None or c < kbest:
                    best, kbest = cand, c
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
    _RES.clear()
    _POST.clear()
    _CORE.clear()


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


WORK_PER_SECOND = 350     # S7: `budget` seconds are counted as this many work units (rotations resynthesised) each


def pauli_optimize_rounds(n, prims, rounds=3, budget=120.0, **kw):
    """pauli_optimize repeated on its own result while the CX count drops (at most `rounds` times).
    S7: the budget is counted in WORK (rotations sent to resynthesis in this call, budget * WORK_PER_SECOND), not in seconds
    of the clock: the number of rounds, and so the result, no longer depends on how busy the machine is (before, a pause of
    the process or a slow machine ended the rounds earlier and gave another circuit)."""
    from .opt import cx_cost
    w0 = _WORK[0]
    kf = kw.get('key') or (lambda n_, p: cx_cost(p))
    cur = pauli_optimize(n, prims, **kw)
    for _ in range(rounds - 1):
        if _WORK[0] - w0 > budget * WORK_PER_SECOND or work_exhausted():
            break
        nxt = pauli_optimize(n, cur, **kw)
        if kf(n, nxt) >= kf(n, cur):
            break
        cur = nxt
    return cur
