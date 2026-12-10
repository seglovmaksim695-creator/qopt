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

TMAX = 10
RUN_TOL = Fraction(1, 10 ** 11)      # a run is replaced only if its rigorous distance to the word is at most this
_STATE = {}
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


def _keys_array(Ms):
    """_key for an array of matrices (L, 2, 2) -> int64 array (L, 8)"""
    f = Ms.reshape(len(Ms), 4)
    a = np.abs(f)
    first = np.argmax(a > 0.3, axis=1)
    z = f[np.arange(len(f)), first]
    f = f * (np.abs(z) / z)[:, None]
    out = np.empty((len(f), 8), dtype=np.int64)
    out[:, 0::2] = np.rint(f.real * 1e6)
    out[:, 1::2] = np.rint(f.imag * 1e6)
    return out


def _cliffords():
    if "cl" not in _STATE:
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
        _STATE["cl"] = list(cl.values())
        for k, (w, _) in cl.items():
            _TABLE[k] = (None, w)                 # key -> (parent key, word appended after the parent's word)
        _STATE["layer"] = (list(cl.keys()), np.array([M for _, M in cl.values()]))
        _STATE["depth"] = 0
    return _STATE["cl"]


def _grow():
    """add the matrices with one more T gate to the table"""
    cl = _cliffords()
    keys, Ms = _STATE["layer"]
    C = np.array([M for _, M in cl])                                    # (24, 2, 2)
    TM = np.einsum("ab,lbc->lac", _T, Ms)                               # T after the parent
    allM = np.einsum("gab,lbc->lgac", C, TM).reshape(-1, 2, 2)          # then a Clifford: index l * 24 + g
    ks = _keys_array(allM)
    new_keys, new_idx = [], []
    for i in range(len(ks)):
        k = tuple(int(x) for x in ks[i])
        if k not in _TABLE:
            _TABLE[k] = (keys[i // 24], ("t",) + cl[i % 24][0])
            new_keys.append(k)
            new_idx.append(i)
    _STATE["layer"] = (new_keys, allM[new_idx])
    _STATE["depth"] += 1


def _word(key):
    parts = []
    while key is not None:
        key, w = _TABLE[key]
        parts.append(w)
    return tuple(g for w in reversed(parts) for g in w)


def find_word(M, tmax=None):
    """float 2x2 unitary -> a word over h / s / t (time order) whose matrix has the same key, with the fewest T gates (at most
    ``tmax``, default TMAX), or None.  A candidate only: the caller bounds the distance rigorously."""
    tmax = TMAX if tmax is None else tmax
    _cliffords()
    keys = _keys_near(M)
    while True:
        for k in keys:
            if k in _TABLE:
                return _word(k)
        if _STATE["depth"] >= tmax:
            return None
        _grow()


def word_table(tmax=None):
    """{key: word} of all 1-qubit Clifford+T matrices with at most ``tmax`` (default TMAX) T gates (builds the whole table)"""
    tmax = TMAX if tmax is None else tmax
    _cliffords()
    while _STATE["depth"] < tmax:
        _grow()
    return {k: _word(k) for k in _TABLE}


def find_axis_form(M):
    """float 2x2 unitary -> (word_first, alpha, word_last) with  M ~ W_last . rz(alpha) . W_first  up to a global phase
    (W_first acts first; both are Clifford words over h / s), or None when M is not Clifford . rz . Clifford.  A candidate only.
    A 2-qubit block resynthesis leaves rotations about a Pauli axis with a generic angle next to the 2-qubit gate (they commute
    with it); in Qiskit's Euler form rz sx rz sx rz the single generic angle is spread over three angles.  This form shows it."""
    cl = _cliffords()
    if "pairs" not in _STATE:
        order = sorted(range(24), key=lambda i: len(cl[i][0]))
        _STATE["pairs"] = sorted(((a, b) for a in order for b in order), key=lambda ab: len(cl[ab[0]][0]) + len(cl[ab[1]][0]))
        _STATE["cdag"] = np.array([c[1].conj().T for c in cl])
    Cd = _STATE["cdag"]
    D = np.einsum("aij,jk,bkl->abil", Cd, M, Cd)            # C_a^dagger M C_b^dagger for all a, b
    off = np.abs(D[:, :, 0, 1]) + np.abs(D[:, :, 1, 0])
    for a, b in _STATE["pairs"]:
        if off[a, b] < 1e-9:
            d = D[a, b]
            alpha = float(np.angle(d[1, 1] / d[0, 0]))
            return cl[b][0], alpha, cl[a][0]
    return None


def find_two_angle_form(M):
    """float 2x2 unitary -> (word_first, b, a, word_last) with  M ~ W_last . rz(a) . h rz(b) h . W_first  up to a global phase
    (two rotations about Z and X between Clifford words), or None.  A candidate only.  Covers a run that sits between two
    resynthesized 2-qubit blocks and carries one free angle of each."""
    cl = _cliffords()
    find_axis_form(np.eye(2, dtype=complex))               # builds the pair order
    Cd = _STATE["cdag"]
    D = np.einsum("aij,jk,bkl->abil", Cd, M, Cd)
    d00 = D[:, :, 0, 0]
    ok = np.abs(d00) > 1e-6
    with np.errstate(divide="ignore", invalid="ignore"):
        r01 = np.where(ok, D[:, :, 0, 1] / d00, 1.0)
        r10 = np.where(ok, D[:, :, 1, 0] / d00, 0.0)
        r11 = np.where(ok, D[:, :, 1, 1] / d00, 0.0)
    cand = ok & (np.abs(r01.real) < 1e-9) & (np.abs(r10 - r01 * r11) < 1e-9)      # R10 = -i e^{ia} t, R01 = -i t, R11 = e^{ia}
    for a_i, b_i in _STATE["pairs"]:
        if cand[a_i, b_i]:
            t = -float(r01[a_i, b_i].imag)
            return cl[b_i][0], 2.0 * math.atan(t), float(np.angle(r11[a_i, b_i])), cl[a_i][0]
    return None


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


def rewrite_runs(circ, axis=True):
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
        # one generic angle in a run is already visible to the prover; two or more may hide a Clifford+T matrix or a single angle
        if sum(1 for nm, prm, _ in run if nm == "rz" and not _is_quarter(prm[0])) >= 2:
            M = _float_matrix(run)
            new = None
            ax = find_axis_form(M) if axis else None
            if ax is not None:
                w1, alpha, w2 = ax
                r = alpha / (math.pi / 4)
                if abs(r - round(r)) > 1e-9:                 # a generic angle: Clifford . rz(alpha) . Clifford
                    new = [(g, (0,), ()) for g in w1] + [("rz", (0,), (alpha,))] + [(g, (0,), ()) for g in w2]
            if new is None:
                word = find_word(M)
                if word is not None:
                    new = [(g, (0,), ()) for g in word]
            if new is None and axis and len(run) > 4:
                two = find_two_angle_form(M)
                if two is not None:
                    w1, bb, aa, w2 = two
                    new = ([(g, (0,), ()) for g in w1] + [("h", (0,), ()), ("rz", (0,), (bb,)), ("h", (0,), ()), ("rz", (0,), (aa,))]
                           + [(g, (0,), ()) for g in w2])
            if new is not None:
                try:
                    b = block_bound([(nm, (0,), prm) for nm, prm, _ in run], new, (0,))
                except CertError:
                    b = None
                if b is not None and b <= RUN_TOL:
                    for g, _, prm in new:
                        getattr(out, g)(*prm, q)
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
