# SPDX-License-Identifier: Apache-2.0
"""E6: 1-qubit runs of a native circuit as Clifford+T words, with a rigorous bound.

Qiskit's 1-qubit resynthesis (Optimize1qGatesDecomposition) rewrites a run such as  sx rz(pi/4) sx rz(pi/2) sx  into
rz(a) sx rz(b) sx rz(c) with Euler angles a, b, c that are NOT fractions of pi (e.g. -2.526..., -2 pi/3, 2.186...), although the
matrix of the run is a Clifford+T matrix.  The symbolic prover reads such angles as unrelated numbers and finds no proof.

:func:`rewrite_runs` replaces every maximal 1-qubit run (library gates rz, sx, x, s, sdg, id, h, t, tdg, z) that contains an angle
which is not a fraction k pi / 4 by a word over {h, s, t} with the same matrix up to a global phase -- WHEN such a word with at most
``TMAX`` T gates exists.  The word is only a candidate found with floats; the distance between the run and the word,
min_phi ||U_run - e^{i phi} U_word||_op, is bounded by ``qoptct.rot.blockcert.block_bound`` (interval arithmetic on integers, the
doubles of the run taken as exact binary fractions) and the run is replaced only if that bound is <= ``RUN_TOL``; the bounds are
summed and returned, the caller adds them to its total.  A run without such a word is left as it is.
"""
import math
from fractions import Fraction

import numpy as np
from qiskit import QuantumCircuit

from ..rot.qasm import std_name

__all__ = ["rewrite_runs", "word_table", "TMAX", "RUN_TOL"]

TMAX = 6
RUN_TOL = Fraction(1, 10 ** 11)      # a run is replaced only if its rigorous distance to the word is at most this
_RUN_GATES = {"rz", "sx", "x", "s", "sdg", "id", "h", "t", "tdg", "z"}
_H = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
_S = np.array([[1, 0], [0, 1j]], dtype=complex)
_T = np.array([[1, 0], [0, np.exp(0.25j * math.pi)]], dtype=complex)
_TABLE = {}


def _key(M):
    """float key of a 2x2 unitary up to a global phase: the first entry (row order) of modulus > 0.3 is made real positive"""
    f = M.reshape(-1)
    for z in f:
        if abs(z) > 0.3:
            M = M * (abs(z) / z)
            break
    return tuple(int(round(v * 1e6)) for z in M.reshape(-1) for v in (z.real, z.imag))


def _keys_near(M):
    """the key and its neighbours (rounding of an entry near a half-integer of the grid): at most a few candidates"""
    return [_key(M), _key(M * np.exp(1e-9j)), _key(M * np.exp(-1e-9j))]


def word_table():
    """{key: word (tuple of 'h' / 's' / 't', time order)} of all 1-qubit Clifford+T matrices with at most TMAX T gates"""
    if _TABLE:
        return _TABLE
    cl = {}                                   # Cliffords: BFS over h, s
    front = [((), np.eye(2, dtype=complex))]
    cl[_key(front[0][1])] = front[0]
    while front:
        nxt = []
        for w, M in front:
            for g, G in (("h", _H), ("s", _S)):
                M2 = G @ M
                k = _key(M2)
                if k not in cl:
                    cl[k] = (w + (g,), M2)
                    nxt.append(cl[k])
        front = nxt
    assert len(cl) == 24
    table = {k: w for k, (w, _) in cl.items()}
    layer = list(cl.values())
    for _ in range(TMAX):
        new = []
        for w, M in layer:
            TM = _T @ M
            for cw, C in cl.values():
                M2 = C @ TM
                k = _key(M2)
                if k not in table:
                    w2 = w + ("t",) + cw
                    table[k] = w2
                    new.append((w2, M2))
        layer = new
    _TABLE.update(table)
    return _TABLE


def _is_quarter(x):
    """True if the double x is within 1e-9 of a multiple of pi/4 (such angles are handled by the prover's own snapping, whose cost
    is bounded there)"""
    r = x / (math.pi / 4)
    return abs(r - round(r)) < 1e-9


def _float_matrix(run):
    M = np.eye(2, dtype=complex)
    for name, prm, op in run:
        M = np.asarray(op.to_matrix(), dtype=complex) @ M
    return M


def rewrite_runs(circ):
    """library-gate circuit -> (circuit, Fraction sum of the rigorous run bounds, number of runs replaced).  See the module doc."""
    from ..rot.blockcert import CertError, block_bound
    n = circ.num_qubits
    pending = [[] for _ in range(n)]          # open run per qubit: [(name, params, op)]
    out = QuantumCircuit(n)
    total = Fraction(0)
    count = 0

    def flush(q):
        nonlocal total, count
        run = pending[q]
        pending[q] = []
        if not run:
            return
        if any(nm == "rz" and not _is_quarter(prm[0]) for nm, prm, _ in run):
            tab = word_table()
            M = _float_matrix(run)
            word = None
            for k in _keys_near(M):
                if k in tab:
                    word = tab[k]
                    break
            if word is not None:
                try:
                    b = block_bound([(nm, (0,), prm) for nm, prm, _ in run], [(g, (0,), ()) for g in word], (0,))
                except CertError:
                    b = None
                if b is not None and b <= RUN_TOL:
                    for g in word:
                        getattr(out, g)(q)
                    total += b
                    count += 1
                    return
        for _, _, op in run:
            out.append(op, [q])

    for ins in circ.data:
        op = ins.operation
        qs = [circ.find_bit(x).index for x in ins.qubits]
        nm = std_name(op)
        if len(qs) == 1 and nm in _RUN_GATES and not ins.clbits:
            try:
                prm = tuple(float(p) for p in op.params)
            except (TypeError, ValueError):
                prm = None
            if prm is not None and all(math.isfinite(p) for p in prm):
                pending[qs[0]].append((nm, prm, op))
                continue
        for q in qs:
            flush(q)
        out.append(op, qs, [circ.find_bit(c).index for c in ins.clbits] if ins.clbits else [])
    for q in range(n):
        flush(q)
    return out, total, count
