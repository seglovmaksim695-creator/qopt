# SPDX-License-Identifier: Apache-2.0
"""E6: rigorous dense proof of a compiled (laid out + routed) circuit against the logical circuit.

Claim proved (the claim of :mod:`qoptct.hw.formal`, with the layout taken EXPLICITLY, no swap network and no guess):
with J the isometry that puts the n logical qubits on the positions ``init_map`` (every other used qubit in |0>) and E the one
that puts them on ``final_map`` (every other used qubit in |0>),

        min_phi || C J  -  e^{i phi} E L ||_op   <=   bound                                  (C compiled, L logical)

Because E L = L_f E (L_f = the logical circuit acting on the final positions) and L_f is unitary, the left side equals
``min_phi || X - e^{i phi} E ||`` with X = L_f^dagger C J, a 2^k x 2^n matrix.  X is computed in IEEE double arithmetic gate by
gate and every source of error is bounded A PRIORI (no tolerance, no sampling):

  reading   Every gate is read by its EXACT Qiskit class (``qoptct.rot.qasm.std_name``: library class, default ctrl_state) or the
            exact class ``ECRGate``; other instructions are replaced by their Qiskit definition (``expand_custom``) or the proof
            is refused.  The meaning of a gate is the mathematical matrix G of its class at the double parameters it carries
            (taken as exact binary fractions).  G is evaluated with mpmath (40 digits) from the formulas below; the float
            matrix Gf that Qiskit returns (``to_matrix``) must agree with it (else: refused), and dG = ||Gf - G||_F is measured
            in mpmath and rounded up.  Gates without parameters: every real / imaginary part of Gf must lie within 4 ulp of one
            of 0, +-1/2, +-1, +-1/sqrt(2) and G is that matrix (checked to be unitary).  So ECR is read as the exact Clifford
            (1/sqrt 2) [[0,0,1,i],[0,0,i,1],[1,-i,0,0],[-i,1,0,0]], sx as the exact (1/2)[[1+i,1-i],[1-i,1+i]], rz(t) as
            diag(e^{-it/2}, e^{it/2}) with t the exact double.
  rounding  A gate with at most m non-zero entries per row is applied as m products and m-1 sums per element (element-wise
            numpy operations only, no BLAS).  With u = 2^-53: a complex product has relative error <= sqrt(2) gamma_2
            (Higham, Accuracy and Stability of Numerical Algorithms, Lemma 3.5; also true with fused multiply-add), products by
            +-1 / +-i are exact, a sum adds a factor (1 + u).  So the computed fl(Gf Xf) differs from Gf Xf entrywise by at
            most a u |Gf| |Xf| with a = m + 2 (a = m - 1 if every non-zero entry is +-1 / +-i), and in Frobenius norm by at most
            a u w ||Xf||_F, w >= || |Gf| ||_op (square root of max row sum times max column sum).
  total     e_new = e_old + (a u w + dG) (2^(n/2) + e_old):  fl(Gf Xf) - G X = [fl - Gf Xf] + (Gf - G) Xf + G (Xf - X), and
            ||Xf||_F <= ||X||_F + e_old = 2^(n/2) + e_old.
  compare   bound = ||Xf - c E||_F (computed, times 1 + 2^-20 for the summation, plus 4 u 2^(n/2) for the subtraction)
                    + e  +  | |c| - 1 | + 4u          (c: a double estimate of the phase; the bound holds for every c)
            and the operator norm is at most the Frobenius norm.  Underflow cannot matter (an absolute error below 1e-300 per
            operation; 1e-200 is added once).

The answer is ``proved-within-eps`` only if bound <= eps (default 1e-9, compared as exact fractions).  Nothing else is ever
claimed here: a large bound means NO ANSWER, never "not equivalent".  Cost: 2^(k+n) complex numbers; refused above
``MAX_LOG2`` or above ``max_work`` element updates.
"""
import math
from fractions import Fraction

import numpy as np

from ..rot.qasm import _special_kind as _kind, std_name

__all__ = ["dense_bound", "dense_proof", "read_gates", "DenseRefused", "MAX_LOG2"]

MAX_LOG2 = 24                 # k + n: 2^24 complex doubles = 256 MB (plus one temporary of the same size)
MAX_WORK = 1 << 36            # gates * 2^(k+n)
U = Fraction(1, 1 << 53)
_SQRT2_UP = Fraction(14142135623730951, 10 ** 16)     # > sqrt(2)
_NICE = (0.0, 0.5, -0.5, 1.0, -1.0)
_EXACT_UNITS = (1.0 + 0j, -1.0 + 0j, 1j, -1j)


class DenseRefused(ValueError):
    """no proof possible by this module (unsupported instruction, too large, formula disagreement)"""



def _has_own_matrix(op):
    """True if Qiskit can give this gate a matrix without its definition (__array__ or an own to_matrix): Operator uses that matrix."""
    if hasattr(op, "__array__"):
        return True
    from qiskit.circuit import Gate
    return getattr(type(op), "to_matrix", Gate.to_matrix) is not Gate.to_matrix

def _mp():
    import mpmath
    return mpmath


def _u3(mp, th, ph, la):
    c, s = mp.cos(th / 2), mp.sin(th / 2)
    return [[c, -mp.expj(la) * s], [mp.expj(ph) * s, mp.expj(ph + la) * c]]


def _base1(mp, name, p):
    """exact (mpmath) 2x2 matrix of a parametrised 1-qubit library gate; p: mpf values of the double parameters"""
    if name in ("p", "u1"):
        return [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.expj(p[0])]]
    if name == "rz":
        return [[mp.expj(-p[0] / 2), mp.mpf(0)], [mp.mpf(0), mp.expj(p[0] / 2)]]
    if name == "rx":
        c, s = mp.cos(p[0] / 2), mp.sin(p[0] / 2)
        return [[c, -1j * s], [-1j * s, c]]
    if name == "ry":
        c, s = mp.cos(p[0] / 2), mp.sin(p[0] / 2)
        return [[c, -s], [s, c]]
    if name in ("u", "u3"):
        return _u3(mp, p[0], p[1], p[2])
    if name == "u2":
        return _u3(mp, mp.pi / 2, p[0], p[1])
    if name == "r":
        c, s = mp.cos(p[0] / 2), mp.sin(p[0] / 2)
        return [[c, -1j * mp.expj(-p[1]) * s], [-1j * mp.expj(p[1]) * s, c]]
    return None


_CTRL = {"cp": "p", "cu1": "p", "crx": "rx", "cry": "ry", "crz": "rz", "cu3": "u3"}


def _true_param(name, params):
    """exact matrix (list of lists of mpmath numbers) of a parametrised library gate, Qiskit conventions (little endian: the
    first qubit is the low bit of the matrix index; the control of a controlled gate is the first qubit)."""
    mp = _mp()
    p = [mp.mpf(x) for x in params]
    b = _base1(mp, name, p)
    if b is not None:
        return b
    V = None
    if name in _CTRL:
        V = _base1(mp, _CTRL[name], p)
    elif name == "cu":
        V = [[mp.expj(p[3]) * x for x in row] for row in _u3(mp, p[0], p[1], p[2])]
    if V is not None:
        M = [[mp.mpf(0)] * 4 for _ in range(4)]
        for i1 in range(2):
            M[2 * i1][2 * i1] = mp.mpf(1)                # control (low bit) = 0: identity
            for j1 in range(2):
                M[2 * i1 + 1][2 * j1 + 1] = V[i1][j1]    # control = 1: V on the target (high bit)
        return M
    c, s = mp.cos(p[0] / 2), mp.sin(p[0] / 2)
    z = mp.mpf(0)
    if name == "rzz":
        a, b2 = mp.expj(-p[0] / 2), mp.expj(p[0] / 2)
        return [[a, z, z, z], [z, b2, z, z], [z, z, b2, z], [z, z, z, a]]
    if name == "rxx":
        return [[c, z, z, -1j * s], [z, c, -1j * s, z], [z, -1j * s, c, z], [-1j * s, z, z, c]]
    if name == "ryy":
        return [[c, z, z, 1j * s], [z, c, -1j * s, z], [z, -1j * s, c, z], [1j * s, z, z, c]]
    raise DenseRefused("no exact formula for gate %s" % name)


def _snap_part(x):
    """real number that a float part of a parameter-free library matrix denotes: 0, +-1/2, +-1 exactly, or +-1/sqrt(2)"""
    mp = _mp()
    for v in _NICE:
        if x == v:
            return mp.mpf(v)
    r = math.sqrt(0.5)
    for sgn in (1.0, -1.0):
        if abs(x - sgn * r) <= 4 * 2.0 ** -53:
            return sgn / mp.sqrt(2)
    raise DenseRefused("matrix entry %r of a parameter-free gate is not one of 0, +-1/2, +-1, +-1/sqrt(2)" % (x,))


_CACHE = {}


def gate_enclosure(name, params, Gf):
    """-> dG (Fraction >= ||Gf - G||_F, G the exact matrix of library gate ``name`` at the double ``params``).
    Raises DenseRefused when the float matrix does not agree with the exact one."""
    mp = _mp()
    key = (name, tuple(params), Gf.tobytes())        # the float matrix is part of the key: the answer is about THIS matrix
    if key in _CACHE:
        return _CACHE[key]
    with mp.workdps(40):
        d = Gf.shape[0]
        if params:
            G = _true_param(name, params)
        else:
            G = [[mp.mpc(_snap_part(float(Gf[i, j].real)), _snap_part(float(Gf[i, j].imag))) for j in range(d)] for i in range(d)]
        if len(G) != d:
            raise DenseRefused("matrix size of %s" % name)
        # the exact matrix must be unitary (guards the formulas and the snapping) ...
        for i in range(d):
            for j in range(d):
                s = sum(G[i][t] * mp.conj(G[j][t]) for t in range(d))
                if abs(s - (1 if i == j else 0)) > mp.mpf(10) ** -30:
                    raise DenseRefused("exact matrix of %s is not unitary" % name)
        # ... and Qiskit's float matrix must be this matrix up to rounding
        tot = mp.mpf(0)
        for i in range(d):
            for j in range(d):
                dz = abs(mp.mpc(float(Gf[i, j].real), float(Gf[i, j].imag)) - G[i][j])
                if dz > mp.mpf(2) ** -42:
                    raise DenseRefused("Qiskit's matrix of %s differs from the exact formula" % name)
                tot += dz * dz
        dg = mp.sqrt(tot) * (1 + mp.mpf(10) ** -20) + mp.mpf(10) ** -30
        f = float(dg)
        f = math.nextafter(math.nextafter(f, math.inf), math.inf)
    out = Fraction(f)
    if len(_CACHE) < 200000:
        _CACHE[key] = out
    return out


def _ecr_class():
    from qiskit.circuit.library import ECRGate
    return ECRGate


def read_gates(circ, qmap=None):
    """-> [(name, qubits, Gf, dG, params)] of a circuit without measurements; exact classes only (see module doc).
    ``qmap``: circuit qubit index -> position (default: identity).  Raises DenseRefused."""
    try:
        circ = _expand(circ)
    except DenseRefused:
        raise
    except Exception as e:
        raise DenseRefused("cannot expand: %s" % e)
    ECR = _ecr_class()
    out = []
    for ins in circ.data:
        op = ins.operation
        kind = _kind(op)
        if kind in ("barrier", "delay", "global_phase"):
            continue
        if kind is not None or ins.clbits or getattr(op, "condition", None) is not None:
            raise DenseRefused("unsupported instruction %s" % op.name)
        if getattr(op, "base_class", type(op)) is ECR:
            name = "ecr"
        else:
            name = std_name(op)
        if name is None:
            raise DenseRefused("not a library gate: %s" % op.name)
        params = []
        for p in op.params:
            if isinstance(p, (bool, complex)) or not isinstance(p, (int, float, np.floating, np.integer)):
                try:
                    if getattr(p, "parameters", None):
                        raise DenseRefused("free parameter in %s" % op.name)
                    p = float(p)
                except DenseRefused:
                    raise
                except Exception:
                    raise DenseRefused("parameter of %s is not a number" % op.name)
            p = float(p)
            if not math.isfinite(p):
                raise DenseRefused("parameter of %s is not finite" % op.name)
            params.append(p)
        qs = [circ.find_bit(q).index for q in ins.qubits]
        if len(set(qs)) != len(qs) or len(qs) > 3:
            raise DenseRefused("unsupported arity of %s" % op.name)
        Gf = np.array(op.to_matrix(), dtype=np.complex128)
        if Gf.shape != (1 << len(qs), 1 << len(qs)) or not np.all(np.isfinite(Gf)):
            raise DenseRefused("matrix of %s" % op.name)
        dG = gate_enclosure(name, params, Gf)
        if qmap is not None:
            qs = [qmap[q] for q in qs]
        out.append((name, qs, Gf, dG, tuple(params)))
    return out


def _qasm2_defined_gate():
    try:
        from qiskit.qasm2.parse import _DefinedGate
        return _DefinedGate
    except Exception:
        return None


def _expand(circ):
    """Every instruction that is neither an exact library gate (std_name) nor exactly ECRGate is replaced by its Qiskit definition,
    recursively (like qoptct.rot.qasm.expand_custom, which would also expand ECR: it is not in the rot gate table)."""
    ECR = _ecr_class()

    def std(op):
        return _kind(op) is not None or std_name(op) is not None or getattr(op, "base_class", type(op)) is ECR
    if all(std(i.operation) for i in circ.data):
        return circ
    out = circ.copy_empty_like()

    def walk(c, qm, depth):
        if depth > 64:
            raise DenseRefused("gate definitions nested too deep")
        for ins in c.data:
            op = ins.operation
            qs = [qm[c.find_bit(q).index] for q in ins.qubits]
            if std(op):
                if ins.clbits:
                    raise DenseRefused("classical bits")
                out.append(op, qs)
                continue
            if ins.clbits or getattr(op, "condition", None) is not None or getattr(op, "blocks", None):
                raise DenseRefused("unsupported instruction %s" % op.name)
            # AUD8 H1-H4: a gate that carries its own matrix (UnitaryGate, PauliEvolutionGate, library composites, user classes with
            # __array__) can differ from its definition; Qiskit's Operator uses the matrix. Expand only gates whose matrix IS their
            # definition: plain gates without __array__, and the OpenQASM 2 reader's defined gates (their matrix is computed from it).
            # Gates of qiskit.circuit.library.standard_gates (rzx, rxx, cu, ...) are expanded too: their definitions are exact
            # identities of their matrices (no synthesis), so the bound is about the same mathematical gate.
            mod = getattr(getattr(op, "base_class", type(op)), "__module__", "")
            if (_has_own_matrix(op) and type(op) is not _qasm2_defined_gate()
                    and not mod.startswith("qiskit.circuit.library.standard_gates")):
                raise DenseRefused("gate with its own matrix (not expanded): %s" % op.name)
            d = getattr(op, "definition", None)
            if d is None:
                raise DenseRefused("gate without definition: %s" % op.name)
            walk(d, qs, depth + 1)
    walk(circ, list(out.qubits), 0)
    return out


def _cost(Gf):
    """(a, w): rounding constant a (in units of u) and w >= || |Gf| ||_op, both Fractions (module doc, 'rounding')"""
    A = np.abs(Gf)
    nz = Gf != 0
    m = int(nz.sum(axis=1).max())
    exact = bool(np.all(np.isin(Gf[nz], _EXACT_UNITS)))
    a = (m - 1) if exact else (m + 2)
    rs = Fraction(float(A.sum(axis=1).max())) * (1 + Fraction(1, 10 ** 9))
    cs = Fraction(float(A.sum(axis=0).max())) * (1 + Fraction(1, 10 ** 9))
    return Fraction(a), max(rs, cs, Fraction(1))      # || |G| ||_op <= sqrt(rs cs) <= max(rs, cs)


def _apply(T, k, Gf, qs):
    """in place: T <- (Gf on positions qs) T, T of shape (2,)*k + (N,); element-wise numpy operations only"""
    d = Gf.shape[0]
    views = []
    for b in range(d):
        idx = [slice(None)] * (k + 1)
        for t, q in enumerate(qs):
            idx[k - 1 - q] = (b >> t) & 1
        views.append(T[tuple(idx)])
    nz = Gf != 0
    if np.array_equal(nz, np.eye(d, dtype=bool)):            # diagonal: in place, one product per element
        for b in range(d):
            g = complex(Gf[b, b])
            if g != 1.0:
                np.multiply(views[b], g, out=views[b])
        return
    rows = [b for b in range(d) if not (nz[b].sum() == 1 and Gf[b, b] == 1.0)]      # rows that change
    new = {}
    for b in rows:
        acc = None
        for c in range(d):
            g = complex(Gf[b, c])
            if g == 0:
                continue
            term = views[c].copy() if g == 1.0 else views[c] * g
            acc = term if acc is None else np.add(acc, term, out=acc)
        new[b] = acc
    for b in rows:
        views[b][...] = new[b]


_RB = 200


def _round_up(x):
    """Fraction -> the next multiple of 2^-200 that is >= x (keeps the denominators of the running error bound small)"""
    return Fraction(-((-x.numerator << _RB) // x.denominator), 1 << _RB)


def _sqrt_pow2_up(n):
    return Fraction(1 << (n // 2)) * (_SQRT2_UP if n % 2 else 1)


def dense_bound(logical, comp, init_map, final_map, max_log2=MAX_LOG2, max_work=MAX_WORK):
    """-> dict(bound=Fraction, k, n, gates, e_apriori, residual) : a rigorous upper bound of
    min_phi || C J - e^{i phi} E L ||_op (module doc).  Raises DenseRefused when no bound can be given."""
    from .check import _compact
    n = logical.num_qubits
    init_map, final_map = [int(x) for x in init_map], [int(x) for x in final_map]
    if len(init_map) != n or len(final_map) != n or len(set(init_map)) != n or len(set(final_map)) != n:
        raise DenseRefused("init_map / final_map are not injective maps of the logical qubits")
    if logical.num_clbits and any(i.clbits for i in logical.data):
        raise DenseRefused("classical bits in the logical circuit")
    order, idx = _compact(comp, init_map, final_map)
    k = len(order)
    if k + n > max_log2:
        raise DenseRefused("too large: k + n = %d > %d" % (k + n, max_log2))
    src = [idx[p] for p in init_map]
    dst = [idx[p] for p in final_map]
    gc = read_gates(comp, qmap={comp.find_bit(q).index: idx.get(comp.find_bit(q).index) for q in comp.qubits})
    for g in gc:
        if any(q is None for q in g[1]):
            raise DenseRefused("gate on an unused qubit")          # cannot happen (_compact collects every gate qubit)
    gl = read_gates(logical)
    N = 1 << n
    if (len(gc) + len(gl)) * (1 << (k + n)) > max_work:
        raise DenseRefused("too much work: %d gates on 2^%d numbers" % (len(gc) + len(gl), k + n))
    cols = np.arange(N, dtype=np.int64)
    r0 = np.zeros(N, dtype=np.int64)
    r1 = np.zeros(N, dtype=np.int64)
    for i in range(n):
        bit = (cols >> i) & 1
        r0 |= bit << src[i]
        r1 |= bit << dst[i]
    X = np.zeros((1 << k, N), dtype=np.complex128)
    X[r0, cols] = 1.0
    T = X.reshape((2,) * k + (N,))
    S = _sqrt_pow2_up(n)
    e = Fraction(0)
    seq = [(Gf, qs, dG) for _, qs, Gf, dG, _ in gc]
    # L_f^dagger: the logical gates in reverse order, each inverted (conjugate transpose: exact), on the final positions
    seq += [(np.ascontiguousarray(Gf.conj().T), [dst[q] for q in qs], dG) for _, qs, Gf, dG, _ in reversed(gl)]
    for Gf, qs, dG in seq:
        a, w = _cost(Gf)
        _apply(T, k, Gf, qs)
        e = _round_up(e + (a * U * w + dG) * (S + e))
    diag = X[r1, cols]
    c = complex(diag.sum())
    if not math.isfinite(abs(c)):
        raise DenseRefused("non-finite numbers")
    c = c / abs(c) if abs(c) > 1e-300 else 1.0 + 0j        # any c gives a valid bound (trace 0: the circuits are far apart)
    X[r1, cols] = diag - c
    res = float(np.sqrt(np.sum(X.real ** 2 + X.imag ** 2)))
    if not math.isfinite(res):
        raise DenseRefused("non-finite residual")
    res_up = Fraction(res) * (1 + Fraction(1, 1 << 20)) + 4 * U * S
    cdev = abs(Fraction(abs(c)) - 1) + 4 * U
    bound = res_up + e + cdev + Fraction(1, 10 ** 200)
    return dict(bound=bound, k=k, n=n, gates=len(seq), e_apriori=float(e), residual=res)


def dense_proof(logical, comp, init_map, final_map, eps="1e-9", max_log2=MAX_LOG2, max_work=MAX_WORK, info=None):
    """-> True if the rigorous bound of :func:`dense_bound` is <= eps, else None (no answer).  Never False.
    ``info`` (dict, optional) receives the numbers or the reason of the refusal."""
    try:
        r = dense_bound(logical, comp, init_map, final_map, max_log2, max_work)
    except DenseRefused as ex:
        if info is not None:
            info["refused"] = str(ex)
        return None
    except MemoryError:
        if info is not None:
            info["refused"] = "memory"
        return None
    if info is not None:
        info.update(bound_upper=float(r["bound"]) * (1 + 1e-12), k=r["k"], n=r["n"], gates=r["gates"], e_apriori=r["e_apriori"],
                    residual=r["residual"])
    e = Fraction(str(eps)) if isinstance(eps, str) else Fraction(eps)
    if e <= 0:
        raise ValueError("eps must be > 0")
    return True if r["bound"] <= e else None
