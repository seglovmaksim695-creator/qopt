# SPDX-License-Identifier: Apache-2.0
"""Exact LOWER BOUNDS on the number of two-qubit gates (Q1).

Scope: circuits of the form  U = L1 * C * L0  where L0, L1 are layers of single-qubit gates (any angles, any matrices)
and C is a Clifford circuit made only of exact Qiskit library Clifford gates (class checked, never the name).
Terminal measurements and barriers are ignored (the bound is about the unitary part).  Anything else -> None.

Facts used (all exact, GF(2) arithmetic only):
  * local gates do not change whether U is a product across a bipartition, nor its operator Schmidt rank (OSR);
  * C is a product C_A (x) C_B  iff  the images C P C^dag (P = X_i, Z_i, i in A) are supported in A;
  * log2 OSR of C across A|B = entanglement of its Choi stabilizer state across (A A')|(B B')
    = rank_GF2(generators restricted to A A') - |A A'|.
Bounds (two-qubit gate counts of ANY circuit equal to U up to global phase):
  * all-to-all, any 2q gates:  >= n - (#connected components of the interaction graph of C)
  * linear nearest neighbour 0-1-..-(n-1), CX/CZ + any 1q gates: >= sum_k log2 OSR(cut k)   (each CX crosses one cut and
    multiplies the OSR by at most 2); with arbitrary 2q gates: >= sum_k ceil(log2 OSR(cut k) / 2).
"""
from collections import deque

_CLIFF1 = ('HGate', 'SGate', 'SdgGate', 'XGate', 'YGate', 'ZGate', 'SXGate', 'SXdgGate', 'IGate')
_CLIFF2 = ('CXGate', 'CZGate', 'SwapGate')


def _cls(op):
    """Exact class; Qiskit singletons report their library class in base_class."""
    return getattr(op, 'base_class', type(op))


def _exact_class(op):
    """-> class name if op is EXACTLY a Qiskit library gate we know (default ctrl_state), else None."""
    from qiskit.circuit import library as lib
    for name in _CLIFF1 + _CLIFF2:
        cls = getattr(lib, name)
        if _cls(op) is cls:
            if name in ('CXGate', 'CZGate') and op.ctrl_state != 1:
                return None
            return name
    return None


def split_local_clifford(qc):
    """QuantumCircuit -> (n, middle) with middle = [(class name, (qubits...))] of the Clifford core C, or (n, None) with
    the reason string instead of the list when the circuit is not  L1 * C * L0 (see module doc)."""
    from qiskit.circuit import Barrier, Gate, Measure
    n = qc.num_qubits
    idx = {q: i for i, q in enumerate(qc.qubits)}
    ops = []
    measured = set()
    for k, ins in enumerate(qc.data):
        op = ins.operation
        qs = tuple(idx[q] for q in ins.qubits)
        if _cls(op) is Barrier:
            continue
        if _cls(op) is Measure:
            measured.update(qs)
            continue
        if getattr(op, 'condition', None) is not None or ins.clbits or not isinstance(op, Gate):
            return n, 'unsupported instruction %s' % op.name
        if measured.intersection(qs):
            return n, 'gate after measurement'
        if op.num_qubits > 2:
            return n, 'gate on more than 2 qubits'
        ops.append((op, qs))
    first, last = {}, {}
    for k, (op, qs) in enumerate(ops):
        if len(qs) == 2:
            for q in qs:
                first.setdefault(q, k)
                last[q] = k
    middle = []
    for k, (op, qs) in enumerate(ops):
        if len(qs) == 1:
            q = qs[0]
            if q not in first or k < first[q] or k > last[q]:
                continue                                   # belongs to L0 or L1 (single-qubit, any matrix)
        name = _exact_class(op)
        if name is None or (len(qs) == 2) != (name in _CLIFF2):
            return n, 'non-Clifford gate %s inside the core' % op.name
        middle.append((name, qs))
    return n, middle


def images(n, middle):
    """Images C P C^dag of P = X_0..X_{n-1}, Z_0..Z_{n-1} as python-int bit rows (bit q: x_q, bit n+q: z_q); phases dropped
    (only supports and GF(2) ranks are used)."""
    rows = [1 << q for q in range(n)] + [1 << (n + q) for q in range(n)]

    def bit(r, k):
        return (r >> k) & 1

    for name, qs in middle:
        for i, r in enumerate(rows):
            if name == 'HGate':
                q = qs[0]
                x, z = bit(r, q), bit(r, n + q)
                r = (r & ~((1 << q) | (1 << (n + q)))) | (z << q) | (x << (n + q))
            elif name in ('SGate', 'SdgGate'):
                q = qs[0]
                r ^= bit(r, q) << (n + q)
            elif name in ('SXGate', 'SXdgGate'):
                q = qs[0]
                r ^= bit(r, n + q) << q
            elif name == 'CXGate':
                c, t = qs
                r ^= bit(r, c) << t
                r ^= bit(r, n + t) << (n + c)
            elif name == 'CZGate':
                a, b = qs
                r ^= (bit(r, b) << (n + a)) ^ (bit(r, a) << (n + b))
            elif name == 'SwapGate':
                a, b = qs
                for off in (0, n):
                    xa, xb = bit(r, off + a), bit(r, off + b)
                    r = (r & ~((1 << (off + a)) | (1 << (off + b)))) | (xb << (off + a)) | (xa << (off + b))
            rows[i] = r                                    # X, Y, Z, I: support unchanged
    return rows


def gf2_rank(vecs):
    """Rank over GF(2) of python-int bit vectors."""
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return len(basis)


def components(n, rows):
    """Connected components of the interaction graph: i ~ j iff an image of X_i or Z_i has support on j."""
    adj = [set() for _ in range(n)]
    for i in range(2 * n):
        src = i % n
        r = rows[i]
        for q in range(n):
            if (r >> q) & 1 or (r >> (n + q)) & 1:
                if q != src:
                    adj[src].add(q)
                    adj[q].add(src)
    seen, comps = set(), []
    for s in range(n):
        if s in seen:
            continue
        comp, dq = [], deque([s])
        seen.add(s)
        while dq:
            u = dq.popleft()
            comp.append(u)
            for v in adj[u] - seen:
                seen.add(v)
                dq.append(v)
        comps.append(sorted(comp))
    return comps


def log2_osr(n, rows, side):
    """log2 of the operator Schmidt rank of C across side | rest (exact, via the Choi stabilizer state)."""
    side = sorted(set(side))
    gens = []
    for i in range(2 * n):
        r, v, pos = rows[i], 0, 0
        for q in side:
            v |= ((r >> q) & 1) << pos
            v |= ((r >> (n + q)) & 1) << (pos + 1)
            pos += 2
        anc = i % n                                        # generator i carries X (i < n) or Z (i >= n) on ancilla anc
        if anc in side:
            k = 2 * side.index(anc)
            v |= 1 << (pos + k + (0 if i < n else 1))
        gens.append(v)
    return gf2_rank(gens) - 2 * len(side)


def count_2q(qc):
    from qiskit.circuit import Barrier, Measure
    return sum(1 for ins in qc.data if len(ins.qubits) == 2 and _cls(ins.operation) not in (Barrier, Measure))


def lower_bound(qc):
    """-> dict(ok, n, why | all_to_all, line_cx, line_any2q, cuts, components, count_2q, optimal_all, optimal_line)."""
    n, middle = split_local_clifford(qc)
    if isinstance(middle, str):
        return dict(ok=False, n=n, why=middle)
    rows = images(n, middle)
    comps = components(n, rows)
    cuts = [log2_osr(n, rows, range(k + 1)) for k in range(n - 1)]
    c2 = count_2q(qc)
    res = dict(ok=True, n=n, components=comps, all_to_all=n - len(comps), cuts=cuts, line_cx=sum(cuts),
               line_any2q=sum((c + 1) // 2 for c in cuts), count_2q=c2)
    res['optimal_all'] = c2 == res['all_to_all']
    # optimal_line compares with a bound on CX/CZ between NEIGHBOURS of the line 0-1-...-(n-1): the circuit itself must be
    # written in exactly those gates (exact classes, no SWAP or other 2q gate, every 2q gate on adjacent wires) (AUD7 H1)
    res['optimal_line'] = c2 == res['line_cx'] and _line_native(qc)
    return res


def _line_native(qc):
    from qiskit.circuit import Barrier, Measure
    from qiskit.circuit.library import CXGate, CZGate
    idx = {q: k for k, q in enumerate(qc.qubits)}
    for ins in qc.data:
        if len(ins.qubits) < 2 or _cls(ins.operation) in (Barrier, Measure):
            continue
        if len(ins.qubits) != 2 or _cls(ins.operation) not in (CXGate, CZGate):
            return False
        a, b = (idx[q] for q in ins.qubits)
        if abs(a - b) != 1:
            return False
    return True


def lower_bound_text(text):
    from ..stdgate import qiskit_read
    qc, _ = qiskit_read(text)
    return lower_bound(qc)


def main(argv=None):
    import json
    import sys
    argv = sys.argv[1:] if argv is None else argv
    out = {}
    for path in argv:
        with open(path) as f:
            r = lower_bound_text(f.read())
        r.pop('components', None)
        out[path] = r
        print(json.dumps(dict(file=path, **r)))
    return 0 if all(r['ok'] for r in out.values()) else 2


if __name__ == '__main__':
    raise SystemExit(main())
