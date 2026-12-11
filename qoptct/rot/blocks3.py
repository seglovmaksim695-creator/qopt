# SPDX-License-Identifier: Apache-2.0
"""L8: re-synthesis of blocks on THREE wires and of Clifford pieces, certified by `cert3` (nothing here is trusted).

`blocks3_pass(qc)` -> (new QuantumCircuit or None, plan, info), the same contract as `blocks.blocks_pass`:
  1. `collect3`: greedy blocks of plain gates on at most three wires (a block ends at the first foreign gate that
     touches one of its wires; single-qubit gates right in front of the block are absorbed),
  2. candidates for a block with exactly three wires (the 2-wire ones belong to `blocks.blocks_pass`):
       a. Clifford block (Qiskit can turn the gates into a `Clifford`): `synth_clifford_bm` -- optimal in the number
          of CX for up to three qubits; the certificate checks such a block EXACTLY (cert3.exact_equal),
       b. CX deletion: the block is written as CX gates with a single-qubit unitary in front of / behind each one;
          one CX at a time is removed and all the single-qubit unitaries are re-fitted numerically (Levenberg-Marquardt
          with an analytic Jacobian, deterministic starts); kept when the fit reaches ~1e-13,
  3. a candidate is taken only with strictly fewer CX and a rigorous bound <= tol (cert3.block_bound3: 8x8 integer balls).
The work of 2b is limited by a count of fits (`work`), not by time, so that results are reproducible.
"""
import math

from .blockcert import CertError, GATES_1Q, GATES_2Q, gate_list
from .cert3 import block_bound3

__all__ = ['blocks3_pass', 'collect3', 'synth3']

COST = {'cx': 1, 'cz': 1, 'swap': 3}
MAX_CX = 12                # a block stops growing at this many CX (the numeric model needs <= 19)
MIN_CX_NUM = 3             # CX deletion only for blocks with at least this many CX
TOL_BLOCK = 1e-12          # per block: larger bound -> block not replaced
FIT_OK = 3e-13             # residual (Frobenius) below which a fit counts as found
WORK = 1500                # fits per pass (all blocks of one circuit together)
STARTS = 3                 # starts per deleted CX
_CACHE = {}


# ---- collection --------------------------------------------------------------------------------------------------
def _plain(g):
    name, w, cl, prm, cond = g
    if cl or cond:
        return False
    return (name in GATES_1Q and len(w) == 1) or (name in GATES_2Q and len(w) == 2 and w[0] != w[1])


def collect3(gl, max_cx=MAX_CX, max_wires=3):
    """gate list -> [(members sorted, wires sorted tuple, cx cost)], disjoint blocks, in the order of their first
    2-qubit gate.  Every block satisfies the gathering rule of the certificate by construction (and the certificate
    checks it again)."""
    n = len(gl)
    plain = [_plain(g) for g in gl]
    taken = [False] * n
    on = {}
    for i, g in enumerate(gl):
        for q in g[1]:
            on.setdefault(q, []).append(i)
    pos = {}
    for q, lst in on.items():
        for k, i in enumerate(lst):
            pos[(q, i)] = k
    out = []
    for i in range(n):
        if taken[i] or not plain[i] or len(gl[i][1]) != 2:
            continue
        W = set(gl[i][1])
        mem = [i]
        ncx = COST[gl[i][0]]
        for j in range(i + 1, n):
            w = set(gl[j][1])
            if not (w & W):
                continue
            ok = plain[j] and not taken[j] and len(W | w) <= max_wires
            if ok and len(w) == 2 and ncx + COST[gl[j][0]] > max_cx:
                ok = False
            if not ok:
                break
            mem.append(j)
            W |= w
            if len(w) == 2:
                ncx += COST[gl[j][0]]
        # single-qubit gates right in front of the first member on each wire
        memset = set(mem)
        front = []
        for q in W:
            first = min(k for k in mem if q in gl[k][1])
            k = pos[(q, first)] - 1
            while k >= 0:
                g = on[q][k]
                if taken[g] or g in memset or not plain[g] or len(gl[g][1]) != 1:
                    break
                front.append(g)
                k -= 1
        mem = sorted(mem + front)
        for k in mem:
            taken[k] = True
        out.append((mem, tuple(sorted(W)), ncx))
    return out


# ---- numeric model: CX skeleton with single-qubit slots ----------------------------------------------------------
_NP = {}


def _tables():
    if not _NP:
        import numpy as np
        E = []
        for w in range(3):
            sh = 2 - w
            T = np.zeros((8, 8, 2, 2))
            for i in range(8):
                for j in range(8):
                    if (i & ~(1 << sh)) == (j & ~(1 << sh)):
                        T[i, j, (i >> sh) & 1, (j >> sh) & 1] = 1.0
            E.append(T.reshape(64, 4))
        P = {}
        for c in range(3):
            for t in range(3):
                if c != t:
                    M = np.zeros((8, 8))
                    for i in range(8):
                        M[i ^ (((i >> (2 - c)) & 1) << (2 - t)), i] = 1.0
                    P[(c, t)] = M
        _NP.update(E=E, P=P)
    return _NP['E'], _NP['P']


def _u3(th, ph, la):
    import numpy as np
    c, s = math.cos(th / 2), math.sin(th / 2)
    el, ep = complex(math.cos(la), math.sin(la)), complex(math.cos(ph), math.sin(ph))
    return np.array([[c, -el * s], [ep * s, ep * el * c]])


def _du3(th, ph, la):
    import numpy as np
    c, s = math.cos(th / 2), math.sin(th / 2)
    el, ep = complex(math.cos(la), math.sin(la)), complex(math.cos(ph), math.sin(ph))
    d_th = np.array([[-s / 2, -el * c / 2], [ep * c / 2, -ep * el * s / 2]])
    d_ph = np.array([[0, 0], [1j * ep * s, 1j * ep * el * c]])
    d_la = np.array([[0, -1j * el * s], [0, 1j * ep * el * c]])
    return d_th, d_ph, d_la


def _angles(m):
    """2x2 unitary -> (theta, phi, lambda) with m = phase * u3 (only a starting point for the fit)."""
    import cmath
    a, b = abs(m[0, 0]), abs(m[1, 0])
    th = 2 * math.atan2(b, a)
    if a > 1e-9 and b > 1e-9:
        al = cmath.phase(m[0, 0])
        return th, cmath.phase(m[1, 0]) - al, cmath.phase(-m[0, 1]) - al
    if a > 1e-9:
        return th, 0.0, cmath.phase(m[1, 1]) - cmath.phase(m[0, 0])
    al = cmath.phase(-m[0, 1])
    return th, cmath.phase(m[1, 0]) - al, 0.0


def _factors(cxs):
    """-> [('u', wire) | ('cx', c, t)] in time order; slot k is the k-th 'u'."""
    fac = [('u', 0), ('u', 1), ('u', 2)]
    for c, t in cxs:
        fac += [('cx', c, t), ('u', c), ('u', t)]
    return fac


def _product(cxs, mats):
    import numpy as np
    E, P = _tables()
    M = np.eye(8, dtype=complex)
    k = 0
    for f in _factors(cxs):
        if f[0] == 'u':
            M = (E[f[1]] @ mats[k].reshape(4)).reshape(8, 8) @ M
            k += 1
        else:
            M = P[(f[1], f[2])] @ M
    return M


class _Fit:
    def __init__(self, cxs, V):
        self.fac = _factors(cxs)
        self.V = V
        self.key = None

    def _eval(self, x):
        import numpy as np
        key = x.tobytes()
        if key == self.key:
            return
        E, P = _tables()
        fac = self.fac
        m = len(fac)
        F, dF = [], []
        k = 0
        for f in fac:
            if f[0] == 'u':
                a = x[1 + 3 * k:4 + 3 * k]
                F.append((E[f[1]] @ _u3(*a).reshape(4)).reshape(8, 8))
                dF.append([(E[f[1]] @ d.reshape(4)).reshape(8, 8) for d in _du3(*a)])
                k += 1
            else:
                F.append(P[(f[1], f[2])])
                dF.append(None)
        R = [np.eye(8, dtype=complex)]
        for j in range(m):
            R.append(F[j] @ R[j])
        L = [None] * m
        acc = np.eye(8, dtype=complex)
        for j in range(m - 1, -1, -1):
            L[j] = acc
            acc = acc @ F[j]
        g = complex(math.cos(x[0]), math.sin(x[0]))
        M = R[m]
        z = g * M - self.V
        J = np.empty((128, len(x)))
        d0 = (1j * g * M).ravel()
        J[:64, 0], J[64:, 0] = d0.real, d0.imag
        col = 1
        for j in range(m):
            if dF[j] is None:
                continue
            for d in dF[j]:
                D = (g * (L[j] @ d @ R[j])).ravel()
                J[:64, col], J[64:, col] = D.real, D.imag
                col += 1
        zz = z.ravel()
        self.r = np.concatenate([zz.real, zz.imag])
        self.J = J
        self.key = key

    def fun(self, x):
        self._eval(x)
        return self.r

    def jac(self, x):
        self._eval(x)
        return self.J


def _fit(cxs, mats0, V, rng, starts, work):
    """-> (slot matrices, residual) of the best fit, or (None, residual)."""
    import numpy as np
    from scipy.optimize import least_squares
    n = 1 + 3 * len(mats0)
    if n > 128:
        return None, 9.0
    x0 = np.zeros(n)
    for k, m in enumerate(mats0):
        x0[1 + 3 * k:4 + 3 * k] = _angles(m)
    M0 = _product(cxs, [_u3(*x0[1 + 3 * k:4 + 3 * k]) for k in range(len(mats0))])
    x0[0] = float(np.angle(np.trace(M0.conj().T @ V)))
    best = (None, 9.0)
    for s in range(starts):
        if work[0] <= 0:
            break
        work[0] -= 1
        x = x0.copy()
        if s:
            x[1:] += rng.normal(0.0, 0.4 * s, n - 1)
        f = _Fit(cxs, V)
        try:
            r = least_squares(f.fun, x, jac=f.jac, method='lm', ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=120)
        except Exception:
            continue
        res = float(np.linalg.norm(r.fun))
        if res < best[1]:
            best = ([_u3(*r.x[1 + 3 * k:4 + 3 * k]) for k in range(len(mats0))], res)
        if res < FIT_OK:
            break
    if best[1] >= FIT_OK:
        return None, best[1]
    return best


def _skeleton(gates, mat1):
    """gates [(name, local wires, params, index)] -> (cxs, slot matrices).  mat1(index) -> 2x2 numpy matrix."""
    import numpy as np
    H = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
    cxs, mats, cur = [], [np.eye(2, dtype=complex) for _ in range(3)], [0, 1, 2]

    def cx(c, t):
        cxs.append((c, t))
        mats.append(np.eye(2, dtype=complex))
        cur[c] = len(mats) - 1
        mats.append(np.eye(2, dtype=complex))
        cur[t] = len(mats) - 1

    for name, w, prm, idx in gates:
        if len(w) == 1:
            mats[cur[w[0]]] = mat1(idx) @ mats[cur[w[0]]]
        elif name == 'cx':
            cx(w[0], w[1])
        elif name == 'cz':
            mats[cur[w[1]]] = H @ mats[cur[w[1]]]
            cx(w[0], w[1])
            mats[cur[w[1]]] = H @ mats[cur[w[1]]]
        elif name == 'swap':
            cx(w[0], w[1])
            cx(w[1], w[0])
            cx(w[0], w[1])
        else:
            raise CertError('gate not supported: %s' % name)
    return cxs, mats


def _delete(cxs, mats, j):
    """Remove CX number j; its two slots are multiplied into the previous slots on the same wires."""
    mats = list(mats)
    wires = [0, 1, 2] + [w for c, t in cxs for w in (c, t)]
    for s in (3 + 2 * j, 4 + 2 * j):
        w = wires[s]
        p = max(k for k in range(s) if wires[k] == w and k not in (3 + 2 * j, 4 + 2 * j))
        mats[p] = mats[s] @ mats[p]
    return cxs[:j] + cxs[j + 1:], mats[:3 + 2 * j] + mats[5 + 2 * j:]


def _reduce(cxs, mats, V, work, seed):
    """Greedy CX deletion.  -> (cxs, mats) with fewer CX, or None."""
    import numpy as np
    rng = np.random.default_rng(seed)
    done = False
    while cxs and work[0] > 0:
        hit = None
        for j in range(len(cxs)):
            if work[0] <= 0:
                break
            c2, m2 = _delete(cxs, mats, j)
            got, res = _fit(c2, m2, V, rng, STARTS, work)
            if got is not None:
                hit = (c2, got)
                break
        if hit is None:
            break
        cxs, mats = hit
        done = True
    return (cxs, mats) if done else None


def _emit(cxs, mats, qs):
    """-> gate list [(name, wires, params)] : rz ry rz per slot (cleaned by blocks._clean), cx."""
    from .blocks import _clean
    raw = []
    k = 0
    for f in _factors(cxs):
        if f[0] == 'u':
            th, ph, la = _angles(mats[k])
            k += 1
            w = (qs[f[1]],)
            raw += [('rz', w, (la,)), ('ry', w, (th,)), ('rz', w, (ph,))]
        else:
            raw.append(('cx', (qs[f[1]], qs[f[2]]), ()))
    return _clean(raw)


# ---- Clifford blocks -----------------------------------------------------------------------------------------------
_CLIFF_OUT = {'h', 'x', 'y', 'z', 's', 'sdg', 'sx', 'sxdg', 'cx', 'cz', 'swap', 'id'}


def _clifford(ops, mem, qs, gl):
    """-> gate list of an optimal-CX Clifford circuit for the block, or None when the block is not Clifford."""
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Clifford
    from qiskit.synthesis import synth_clifford_bm
    from .qasm import std_name
    loc = QuantumCircuit(len(qs))
    for i in mem:
        loc.append(ops[i], [qs.index(x) for x in gl[i][1]])
    try:
        sub = synth_clifford_bm(Clifford(loc))
    except Exception:
        return None
    out = []
    for ins in sub.data:
        nm = std_name(ins.operation)
        if nm not in _CLIFF_OUT or ins.operation.params:
            return None
        if nm == 'id':
            continue
        out.append((nm, tuple(qs[sub.find_bit(q).index] for q in ins.qubits), ()))
    return out


def _cx_count(gates):
    return sum(COST.get(g[0], 0) for g in gates)


def synth3(ops, mem, qs, gl, cx_old, work, numeric=True):
    """-> (new gate list, kind) with fewer CX than cx_old, or None.  Untrusted."""
    from qiskit.quantum_info import Operator
    sig = (tuple((gl[i][0], tuple(qs.index(x) for x in gl[i][1]), gl[i][3]) for i in mem), bool(numeric))
    hit = _CACHE.get(sig)
    if hit is not None:
        if hit[0] is None:
            return None
        return [(nm, tuple(qs[x] for x in w), prm) for nm, w, prm in hit[0]], hit[1]
    best = None
    cl = _clifford(ops, mem, qs, gl)
    if cl is not None and _cx_count(cl) < cx_old:
        best = (cl, 'clifford')
    elif cl is None and numeric and cx_old >= MIN_CX_NUM and work[0] > 0:
        gates = [(gl[i][0], tuple(qs.index(x) for x in gl[i][1]), gl[i][3], i) for i in mem]
        try:
            cxs, mats = _skeleton(gates, lambda i: Operator(ops[i]).data)
            V = _product(cxs, mats)
            r = _reduce(cxs, mats, V, work, seed=len(mem) * 1000 + cx_old)
        except CertError:
            r = None
        if r is not None:
            new = _emit(r[0], r[1], qs)
            if _cx_count(new) < cx_old:
                best = (new, 'numeric')
        if work[0] <= 0 and best is None:
            return None                      # out of work: not cached (another pass may try again)
    if len(_CACHE) > 50000:
        _CACHE.clear()
    if best is None:
        _CACHE[sig] = (None, None)
        return None
    _CACHE[sig] = ([(nm, tuple(qs.index(x) for x in w), prm) for nm, w, prm in best[0]], best[1])
    return best


_MK = None


def _mk(name, prm):
    global _MK
    if _MK is None:
        from qiskit.circuit.library import standard_gates as sg
        _MK = dict(rz=sg.RZGate, ry=sg.RYGate, cx=sg.CXGate, t=sg.TGate, s=sg.SGate, sdg=sg.SdgGate, tdg=sg.TdgGate,
                   z=sg.ZGate, y=sg.YGate, x=sg.XGate, h=sg.HGate, sx=sg.SXGate, sxdg=sg.SXdgGate, cz=sg.CZGate,
                   swap=sg.SwapGate)
    return _MK[name](*prm)


def blocks3_pass(qc, tol_block=TOL_BLOCK, objective='cx', work=WORK, numeric=True):
    """-> (new QuantumCircuit or None, plan, info).  plan = [(members, new_len)] for `cert3.certify3`."""
    gl = gate_list(qc)
    ops = [ins.operation for ins in qc.data]
    plan, repl = [], {}
    info = dict(blocks=0, replaced=0, cx_before=0, cx_after=0, clifford=0, numeric=0)
    wk = [int(work)]
    for mem, qs, cx_old in collect3(gl):
        if len(qs) != 3 or cx_old < 2:
            continue
        info['blocks'] += 1
        try:
            r = synth3(ops, mem, qs, gl, cx_old, wk, numeric=numeric)
        except Exception:                        # any failure of the untrusted synthesis: the block stays
            r = None
        if r is None:
            continue
        new, kind = r
        cx_new = _cx_count(new)
        if objective != 'cx':
            from .depth import gate_depth
            d_old = gate_depth([(gl[i][0], gl[i][1]) for i in mem])
            d_new = gate_depth(new)
            if (objective == 'depth' and d_new > d_old) or (objective == 'balanced' and d_new - d_old > cx_old - cx_new):
                info['rejected_depth'] = info.get('rejected_depth', 0) + 1
                continue
        try:
            bnd = block_bound3([(gl[i][0], gl[i][1], gl[i][3]) for i in mem], new, qs)
        except CertError:
            continue
        if bnd > tol_block:
            info['rejected_bound'] = info.get('rejected_bound', 0) + 1
            continue
        plan.append((mem, len(new)))
        repl[mem[-1]] = new
        info['replaced'] += 1
        info[kind] += 1
        info['cx_before'] += cx_old
        info['cx_after'] += cx_new
    info['work_left'] = wk[0]
    if not plan:
        return None, plan, info
    skip = {i for mem, _ in plan for i in mem}
    out = qc.copy_empty_like()
    for i, ins in enumerate(qc.data):
        if i in repl:
            for nm, w, prm in repl[i]:
                out.append(_mk(nm, prm), [qc.qubits[x] for x in w])
        elif i not in skip:
            out.append(ins)
    return out, plan, info
