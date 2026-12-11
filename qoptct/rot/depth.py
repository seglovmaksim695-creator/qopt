# SPDX-License-Identifier: Apache-2.0
"""Depth tools (D1): commutation-aware gate scheduling and an independent permutation check.

Nothing here is trusted by the proofs: a scheduled circuit is written as text and PROVED against the input by the same
prover as before (`qoptct rot optimize` / `pauli`); for the `--blocks` result (certificate of R6) `check_permutation`
verifies independently that the scheduled gate list is the certified list with only commuting gates exchanged.

Wire types.  Every gate is a sum of tensor products whose factor on each wire is I or ONE Pauli letter:
    p / u1 / rz / z / s / sdg / t / tdg / cz         -> 'Z' on their wires
    x / rx / sx / sxdg                                -> 'X'
    y / ry                                            -> 'Y'
    cx                                                -> 'Z' on the control, 'X' on the target
Two gates whose letters agree on EVERY shared wire commute (all products of their terms commute).  Everything else
(h, swap, unknown, anything with a condition) has the unique type None: it commutes with nothing that shares a wire.
"""

__all__ = ['wire_types', 'gate_depth', 'schedule', 'check_permutation', 'ladder_tree']

_Z = {'p', 'u1', 'rz', 'z', 's', 'sdg', 't', 'tdg'}
_X = {'x', 'rx', 'sx', 'sxdg'}
_Y = {'y', 'ry'}
_COST = {'swap': 3}


def wire_types(name, nw):
    """-> tuple of wire letters (len nw) or None (no commutation)."""
    if nw == 1:
        if name in _Z:
            return ('Z',)
        if name in _X:
            return ('X',)
        if name in _Y:
            return ('Y',)
        return None
    if nw == 2:
        if name == 'cx':
            return ('Z', 'X')
        if name == 'cz':
            return ('Z', 'Z')
    return None


def gate_depth(gates):
    """Depth of a list of (name, wires, ...) as Qiskit counts it after decomposition (swap = 3 layers)."""
    t = {}
    d = 0
    for g in gates:
        ws = g[1]
        k = max((t.get(w, 0) for w in ws), default=0) + _COST.get(g[0], 1)
        for w in ws:
            t[w] = k
        if k > d:
            d = k
    return d


def ladder_tree(qs):
    """CX list (control, target) of a parity tree over qs ending on the last surviving wire, and that wire.
    Same number of CX as the star ladder (k - 1), depth ceil(log2 k)."""
    w = list(qs)
    ops = []
    while len(w) > 1:
        nxt = []
        for i in range(0, len(w) - 1, 2):
            ops.append((w[i], w[i + 1]))
            nxt.append(w[i + 1])
        if len(w) % 2:
            nxt.append(w[-1])
        w = nxt
    return ops, w[0]


def schedule(gates, gate_wires=lambda g: g[1], gate_type=None):
    """Commutation-aware list scheduling.  -> new list (a permutation of `gates`), layer by layer.
    A gate is ready when on each of its wires every earlier unscheduled gate has the same wire letter (so they commute).
    A layer takes ready gates with disjoint wires, longest remaining chain first (chain = through the next run of
    non-commuting gates on each wire), ties by original position.  Deterministic."""
    m = len(gates)
    if m < 3:
        return list(gates)
    ws_of = [tuple(gate_wires(g)) for g in gates]
    let = []                                  # per gate: {wire: letter}; unique letter for gates without a type
    for i, g in enumerate(gates):
        ty = gate_type(g) if gate_type else wire_types(g[0], len(ws_of[i]))
        if ty is None:
            let.append({w: ('U', i) for w in ws_of[i]})
        else:
            let.append(dict(zip(ws_of[i], ty)))
    per = {}
    for i in range(m):
        for w in ws_of[i]:
            per.setdefault(w, []).append(i)
    runs_of = {}                              # (gate, wire) -> run (list of gate indices) following this gate's run
    for w, lst in per.items():
        runs, cur, curl = [], [], None
        for i in lst:
            l = let[i][w]
            if cur and l == curl:
                cur.append(i)
            else:
                if cur:
                    runs.append(cur)
                cur, curl = [i], l
        if cur:
            runs.append(cur)
        for a, b in zip(runs, runs[1:]):
            for i in a:
                runs_of[(i, w)] = b
    prio = [1] * m
    runmax = {}
    for i in range(m - 1, -1, -1):
        best = 0
        for w in ws_of[i]:
            r = runs_of.get((i, w))
            if r is not None:
                key = id(r)
                if key not in runmax:
                    runmax[key] = max(prio[j] for j in r)
                if runmax[key] > best:
                    best = runmax[key]
        prio[i] = best + _COST.get(gates[i][0], 1)
    pos = {w: 0 for w in per}
    done = [False] * m

    def front(w):
        lst = per[w]
        p = pos[w]
        while p < len(lst) and done[lst[p]]:
            p += 1
        pos[w] = p
        if p >= len(lst):
            return ()
        l0 = let[lst[p]][w]
        grp = [lst[p]]
        k = p + 1
        while k < len(lst):
            j = lst[k]
            if not done[j]:
                if let[j][w] != l0:
                    break
                grp.append(j)
            k += 1
        return grp
    out = []
    left = m
    while left:
        fr = {w: set(front(w)) for w in per if pos[w] < len(per[w])}
        cand = set()
        for s in fr.values():
            cand |= s
        ready = [i for i in cand if all(i in fr[w] for w in ws_of[i])]
        ready.sort(key=lambda i: (-prio[i], i))
        used = set()
        for i in ready:
            if used.isdisjoint(ws_of[i]):
                used.update(ws_of[i])
                done[i] = True
                out.append(gates[i])
                left -= 1
    return out


def check_permutation(old, new, wires, kinds):
    """INDEPENDENT check.  old, new: lists of hashable gate keys; wires(key) -> tuple; kinds(key) -> tuple of letters or
    None (see `wire_types`).  True iff `new` is `old` with only gates exchanged that commute (equal letters on every
    shared wire).  Identical keys are matched in order of appearance (they commute with each other when they have
    letters, and are never exchanged when they do not)."""
    if len(old) != len(new):
        return False
    seen = {}
    where = {}
    for i, k in enumerate(old):
        where.setdefault(k, []).append(i)
    ptr = {k: 0 for k in where}
    perm = []                               # perm[j] = index in old of new[j]
    for k in new:
        lst = where.get(k)
        if lst is None or ptr[k] >= len(lst):
            return False
        perm.append(lst[ptr[k]])
        ptr[k] += 1
    rank = {}                               # per wire: old index list -> run id by letter
    runid = {}
    cnt = {}
    for i, k in enumerate(old):
        ws = wires(k)
        ty = kinds(k)
        for a, w in enumerate(ws):
            l = None if ty is None else ty[a]
            last = cnt.get(w)
            if l is not None and last is not None and last[0] == l:
                rid = last[1]
            else:
                rid = (last[1] + 1) if last is not None else 0
            cnt[w] = (l, rid)
            runid[(i, w)] = rid
    top = {}
    for j in range(len(new)):
        i = perm[j]
        for w in wires(old[i]):
            r = runid[(i, w)]
            if r < top.get(w, -1):
                return False
            top[w] = r
    return True


class GateList(list):
    """A gate list that carries the global-phase change its rewriting needs (`gph`, an Ang added to the circuit's)."""
    gph = None


_PH_CONST = {'z': (1, 1), 's': (1, 2), 'sdg': (-1, 2), 't': (1, 4), 'tdg': (-1, 4)}


def _phase_angle(g):
    """Angle (Ang) of a diagonal phase gate P(a) = diag(1, e^{ia}) given as p / u1 / z / s / sdg / t / tdg, else None."""
    from fractions import Fraction
    from .angle import Ang
    if g[0] in ('p', 'u1') and len(g[2]) == 1:
        return g[2][0]
    if g[0] in _PH_CONST:
        a, b = _PH_CONST[g[0]]
        return Ang.pi(Fraction(a, b))
    return None


def compress_1q(gates):
    """D2: native rotations instead of Hadamard sandwiches.  Exact identities (H P(a) H = e^{ia/2} RX(a); S RX S^dag = RY):
        h P(a) h             -> rx(a)          global phase  + a/2
        sdg h P(a) h s       -> ry(a)          global phase  + a/2     (time order: sdg first)
        s h P(a) h sdg       -> ry(-a)         global phase  + a/2
        h s h -> sx, h sdg h -> sxdg           global phase  0
    on consecutive single-wire gates only.  -> GateList (same CX, fewer layers) with .gph.  Nothing here is trusted:
    the written text is PROVED against the input as before."""
    from fractions import Fraction
    from .angle import Ang
    gates = list(gates)
    m = len(gates)
    runs = {}                                  # wire -> current run (indices of consecutive 1-wire gates)
    done = []
    for i, g in enumerate(gates):
        if len(g[1]) == 1 and g[0] in ('h', 'p', 'u1', 'z', 's', 'sdg', 't', 'tdg'):
            runs.setdefault(g[1][0], []).append(i)
        else:
            for w in g[1]:
                r = runs.pop(w, None)
                if r:
                    done.append(r)
    done.extend(r for r in runs.values() if r)
    repl = {}                                  # first index -> replacement gate
    drop = set()
    gph = Ang()
    for run in done:
        k = 0
        while k < len(run):
            seg = [gates[j] for j in run[k:k + 5]]
            names = [g[0] for g in seg]
            q = gates[run[k]][1]
            if len(seg) == 5 and names[1] == 'h' and names[3] == 'h' and (names[0], names[4]) in (('sdg', 's'), ('s', 'sdg')) \
                    and _phase_angle(seg[2]) is not None:
                a = _phase_angle(seg[2])
                sign = 1 if names[0] == 'sdg' else -1
                repl[run[k]] = ('ry', q, (a if sign == 1 else -a,))
                drop.update(run[k + 1:k + 5])
                gph = gph + a.scale(Fraction(1, 2))
                k += 5
                continue
            if len(seg) >= 3 and names[0] == 'h' and names[2] == 'h':
                a = _phase_angle(seg[1])
                if a is not None:
                    if names[1] == 's':
                        repl[run[k]] = ('sx', q, ())
                    elif names[1] == 'sdg':
                        repl[run[k]] = ('sxdg', q, ())
                    else:
                        repl[run[k]] = ('rx', q, (a,))
                        gph = gph + a.scale(Fraction(1, 2))
                    drop.update(run[k + 1:k + 3])
                    k += 3
                    continue
            k += 1
    out = GateList()
    for i, g in enumerate(gates):
        if i in drop:
            continue
        out.append(repl.get(i, g))
    out.gph = gph
    return out


def writer_variants(n, prims, pg, c, named, depth_mode):
    """[(tag, gate list)] best first, the default writer (star ladders, input order) always last.  depth_mode None: only
    the default.  'free': tree ladders and / or commutation scheduling when they give a strictly smaller depth (CX is the
    same in every variant: only ladder shape and gate order change)."""
    from .opt import name_gates
    from .qasm import prims_to_circ

    def gates(ladder):
        oc = prims_to_circ(n, prims, pg, c.params, None, c.measures, c.ncl, ladder=ladder)
        return name_gates(oc.gates) if named else oc.gates
    base = gates('star')
    if depth_mode is None:
        return [('default', base)]
    cands = [('default', base)]
    tree = gates('tree')
    if tree != base:
        cands.append(('tree', tree))
    for tag, g in list(cands):
        cr = compress_1q(g)                   # D2: native rx / ry / sx instead of h p h
        if len(cr) < len(g):
            cands.append((tag + '+rot', cr))
    for tag, g in list(cands):
        sg = GateList(schedule(g))
        sg.gph = getattr(g, 'gph', None)
        cands.append((tag + '+sched', sg))
    d = {t: gate_depth(g) for t, g in cands}
    best = sorted(cands, key=lambda tg: (d[tg[0]], tg[0] != 'default'))
    out = [tg for tg in best if tg[0] != 'default' and d[tg[0]] < d['default']][:2]
    return out + [cands[0]]


def prims_depth(n, prims, sched=False):
    """Depth of the text `prims` would be written as (tree ladders; named phase gates); sched: after commutation scheduling."""
    from .opt import name_gates
    from .qasm import prims_to_circ
    g = name_gates(prims_to_circ(n, prims, 'p', None, None, None, 0, ladder='tree').gates)
    return gate_depth(schedule(g) if sched else g)


def prims_depth_acc(n, prims):
    """Q2: the depth the writer will reach, as closely as it can be computed without proving: tree ladders, then (a) as is and
    (b) native rx / ry / sx instead of h p h (`compress_1q`), each after commutation scheduling; the smallest.  Slower than
    `prims_depth`; used to compare a few finished candidates, not inside the window search."""
    from .opt import name_gates
    from .qasm import prims_to_circ
    g = name_gates(prims_to_circ(n, prims, 'p', None, None, None, 0, ladder='tree').gates)
    return min(gate_depth(schedule(g)), gate_depth(schedule(compress_1q(g))))


_NOSCHED = ('measure', 'reset', 'barrier', 'delay', 'if_else', 'while_loop', 'for_loop', 'switch_case')


def schedule_text(base_text, ver3):
    """Certified text -> (scheduled text or None, info).  The scheduled text is the same gate list with only commuting
    gates exchanged (`check_permutation` below, independent of `schedule`), written by Qiskit; None when the circuit has
    measurements / classical control / barriers, when no depth is gained, or when the check fails."""
    from qiskit import qasm2, qasm3
    from .blocks import read_text
    qc = read_text(base_text)
    data = list(qc.data)
    tail = len(data)                 # terminal measurements / barriers stay where they are; only the gate prefix is scheduled
    while tail and data[tail - 1].operation.name in ('measure', 'barrier'):
        tail -= 1
    head_ins, tail_ins = data[:tail], data[tail:]
    from .qasm import _special_kind, std_name
    if any(i.operation.name in _NOSCHED or i.operation.name == 'global_phase' or _special_kind(i.operation) is not None
           or getattr(i.operation, 'condition', None) for i in head_ins):
        return None, dict(why='non-unitary instructions')
    if any(i.clbits for i in head_ins):
        return None, dict(why='classical bits in the gate part')
    idx = {q: k for k, q in enumerate(qc.qubits)}
    keys = []
    for ins in head_ins:
        op = ins.operation
        nm = std_name(op)                 # D2: EXACT Qiskit library class, never the name (FIX6 / AUD6 rule)
        if nm is None:
            return None, dict(why='gate %r is not exactly a standard library gate' % op.name)
        keys.append((nm, tuple(idx[q] for q in ins.qubits), tuple(repr(p) for p in op.params)))
    d0 = gate_depth(keys)
    order = list(range(len(keys)))
    tmap = {}
    for i, k in enumerate(keys):
        tmap.setdefault(k, []).append(i)
    new_keys = schedule(keys)
    d1 = gate_depth(new_keys)
    if d1 >= d0:
        return None, dict(depth_before=d0, depth_after=d1)
    ok = check_permutation(keys, new_keys, lambda k: k[1], lambda k: wire_types(k[0], len(k[1])))
    if not ok:
        return None, dict(why='permutation check failed')
    ptr = {k: 0 for k in tmap}
    out = qc.copy_empty_like()
    for k in new_keys:
        i = tmap[k][ptr[k]]
        ptr[k] += 1
        out.append(head_ins[i])
    for ins in tail_ins:
        out.append(ins)
    txt = (qasm3 if ver3 else qasm2).dumps(out)
    # the written text must read back to exactly the scheduled gate list (names, wires, parameters)
    qb = read_text(txt)
    idb = {q: k for k, q in enumerate(qb.qubits)}
    bdata = list(qb.data)
    if len(bdata) != len(data) or [(i.operation.name, tuple(idb[q] for q in i.qubits), tuple(qb.find_bit(c).index for c in i.clbits))
                                   for i in bdata[len(new_keys):]] != \
            [(i.operation.name, tuple(idx[q] for q in i.qubits), tuple(qc.find_bit(c).index for c in i.clbits)) for i in tail_ins]:
        return None, dict(why='read-back check failed (tail)')
    if any(std_name(i.operation) is None for i in bdata[:len(new_keys)]):
        return None, dict(why='read-back check failed (gate class)')
    back = [(std_name(i.operation), tuple(idb[q] for q in i.qubits), tuple(repr(p) for p in i.operation.params)) for i in bdata[:len(new_keys)]]
    if len(back) != len(new_keys) or not check_permutation(keys, back, lambda k: k[1], lambda k: wire_types(k[0], len(k[1]))):
        return None, dict(why='read-back check failed')
    return txt, dict(depth_before=d0, depth_after=d1)


def count_text(text):
    """(CX, depth) of a QASM text in ONE basis: Qiskit transpile to ['cx', 'u'] at optimization_level 0 (swap = 3 CX, every
    single-qubit gate = one layer).  Same counting for the input and the output."""
    r = _COUNT.get(text)
    if r is None:                # S7: a pure function of the text, asked for several times per run (parsing dominates)
        from qiskit import transpile
        from .blocks import read_text
        q = transpile(read_text(text), basis_gates=['cx', 'u'], optimization_level=0)
        if len(_COUNT) >= 8:
            _COUNT.clear()
        r = _COUNT[text] = (q.count_ops().get('cx', 0), q.depth())
    return r


_COUNT = {}


def input_guard(text, out_text, rep, objective, cx_key):
    """D2: an optimizer result that is deeper than the input and has no fewer CX is worse than doing nothing.  Then the
    INPUT text is returned (identity: equal by construction, nothing to prove).  `cx_key(objective, cx, depth, cx_in, depth_in)`
    is `cli.objective_key`.  -> (text, rep), possibly the unchanged pair.  Never applied when the output QASM version
    differs from the input's."""
    try:
        if rep.get('version_in') != rep.get('version_out'):
            return out_text, rep
        cx_i, d_i = count_text(text)
        cx_o, d_o = count_text(out_text)
        ki = cx_key(objective, cx_i, d_i, cx_i, d_i)
        ko = cx_key(objective, cx_o, d_o, cx_i, d_i)
        rep['depth_guard'] = dict(input=(cx_i, d_i), output=(cx_o, d_o), kept='output')
        if ki is not None and (ko is None or ki < ko):
            rep['depth_guard']['kept'] = 'input'
            rep.update(status='PROVED', verification='identity-input-returned', stage='input-kept')
            return text, rep
    except Exception as e:                       # never let the guard break an optimization
        rep['depth_guard'] = dict(error='%s: %s' % (type(e).__name__, str(e)[:200]))
    return out_text, rep
