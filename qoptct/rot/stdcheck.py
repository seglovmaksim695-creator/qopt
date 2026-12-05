# SPDX-License-Identifier: Apache-2.0
"""Independent reading of an OpenQASM text by a STANDARD reader (Qiskit: qiskit.qasm2 / qiskit.qasm3) and comparison
with the reading of qoptct.rot.qasm (FIX1, after the audit finding AUD1 K1).

Why: a proof made on our own reading of a file says nothing about what other tools see in that file.  `rot fold`
therefore reads the input and the written output a second time with Qiskit and requires that both readings are the
same circuit up to floating-point rounding: same gates on the same qubits (compared on the primitive form h / x / cx /
swap / phase), every angle equal within a relative tolerance (default 1e-9; a misreading such as integer division
changes an angle by far more), parameters with the same coefficients.  When the gate structure differs (for example
a gate that Qiskit decomposes differently) the two readings are compared as matrices (Qiskit Operator, at most
MAX_DENSE qubits, parameters bound to random values).  Anything else is "not confirmed" and `rot fold` then does not
answer PROVED.
"""
import math
import random

from .circuit import Unsupported
from .qasm import Circ, from_qiskit_circ, to_qiskit_circ, _qk_classes, _QK_ALIAS

MAX_DENSE = 10
TOL = 1e-9
TWO_PI = 2 * math.pi


def qiskit_read(text):
    """OpenQASM 2 / 3 text -> (QuantumCircuit, reader name).  Raises whatever Qiskit raises."""
    import qiskit
    from qiskit import qasm2, qasm3
    head = text.lstrip()
    if head.startswith('OPENQASM 3'):
        return qasm3.loads(text), 'qiskit.qasm3 (qiskit %s)' % qiskit.__version__
    return (qasm2.loads(text, include_path=qasm2.LEGACY_INCLUDE_PATH,
                        custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS),
            'qiskit.qasm2 legacy qelib1 (qiskit %s)' % qiskit.__version__)


def flatten(qc):
    """QuantumCircuit -> equal QuantumCircuit made only of the gate classes of qoptct.rot.qasm.GATES (exact class),
    measure, barrier and global_phase; any other instruction is replaced by its definition (recursively)."""
    from qiskit import QuantumCircuit
    std = _qk_classes()
    out = QuantumCircuit(qc.num_qubits, qc.num_clbits)
    out.global_phase = qc.global_phase

    def walk(circ, qmap, cmap, depth):
        if depth > 64:
            raise Unsupported('definitions nested too deep in the standard reading')
        for ins in circ.data:
            op = ins.operation
            qs = [qmap[circ.find_bit(q).index] for q in ins.qubits]
            cs = [cmap[circ.find_bit(c).index] for c in ins.clbits]
            name = _QK_ALIAS.get(op.name, op.name)
            cls = std.get(name)
            # exact class (singleton gates report it as base_class): a user gate that merely has a standard NAME
            # (e.g. its own `gate rzz ...`) is expanded through its definition, never taken for the library gate
            std_op = cls is not None and getattr(op, 'base_class', type(op)) is cls
            if op.name in ('measure', 'barrier', 'global_phase') or std_op:
                out.append(op, [out.qubits[i] for i in qs], [out.clbits[i] for i in cs])
                continue
            d = getattr(op, 'definition', None)
            if d is None:
                raise Unsupported('the standard reader gives an instruction without definition: %s' % op.name)
            out.global_phase = out.global_phase + d.global_phase
            walk(d, qs, cs, depth + 1)
    walk(qc, list(range(qc.num_qubits)), list(range(qc.num_clbits)), 0)
    return out


def _split(A):
    """Ang -> (constant value as float, {other key: float coefficient})."""
    const = float(A.c.get('pi', 0)) * math.pi + float(A.c.get('rad', 0))
    return const, {k: float(v) for k, v in A.c.items() if k not in ('pi', 'rad')}


def _close(x, y, tol, periodic):
    d = x - y
    if periodic:
        d = math.remainder(d, TWO_PI)
    return abs(d) <= tol * max(1.0, abs(x), abs(y))


def angles_close(A, B, tol=TOL, periodic=True):
    ca, fa = _split(A)
    cb, fb = _split(B)
    if set(fa) != set(fb):
        return False
    if any(not _close(fa[k], fb[k], tol, False) for k in fa):
        return False
    return _close(ca, cb, tol, periodic)


def _structure(ours, theirs, tol):
    """-> (same up to global phase, same global phase) or None when the primitive structures differ."""
    na, pa = ours.prims()
    nb, pb = theirs.prims()
    ga = [p[1] for p in pa if p[0] == 'gph']
    gb = [p[1] for p in pb if p[0] == 'gph']
    pa = [p for p in pa if p[0] != 'gph']
    pb = [p for p in pb if p[0] != 'gph']
    if na != nb or len(pa) != len(pb):
        return None
    for a, b in zip(pa, pb):
        if a[0] != b[0]:
            return None
        if a[0] == 'ph':
            if tuple(a[1]) != tuple(b[1]):
                return None
            if not angles_close(a[2], b[2], tol):
                return False, False
        elif a != b:
            return None
    from .angle import Ang
    sa, sb = Ang(), Ang()
    for g in ga:
        sa = sa + g
    for g in gb:
        sb = sb + g
    return True, angles_close(sa, sb, tol)


def _unitary_part(qc):
    from qiskit import QuantumCircuit
    out = QuantumCircuit(qc.num_qubits)
    out.global_phase = qc.global_phase
    for ins in qc.data:
        if ins.operation.name in ('measure', 'barrier'):
            continue
        out.append(ins.operation, [out.qubits[qc.find_bit(q).index] for q in ins.qubits])
    return out


def _dense(ours, flat, trials=3, seed=12345):
    """-> (same up to global phase, same global phase) by Qiskit Operator with random parameter values."""
    import numpy as np
    from qiskit.quantum_info import Operator
    a = _unitary_part(to_qiskit_circ(Circ(ours.n, ours.gates, ours.gphase, ours.params)))
    b = _unitary_part(flat)
    rng = random.Random(seed)
    up, ex = True, True
    for _ in range(trials if (a.parameters or b.parameters) else 1):
        names = sorted({p.name for p in a.parameters} | {p.name for p in b.parameters})
        val = {nm: rng.uniform(-math.pi, math.pi) for nm in names}
        A = Operator(a.assign_parameters({p: val[p.name] for p in a.parameters}) if a.parameters else a)
        B = Operator(b.assign_parameters({p: val[p.name] for p in b.parameters}) if b.parameters else b)
        up = up and bool(A.equiv(B, atol=1e-8))
        ex = ex and bool(np.allclose(A.data, B.data, atol=1e-8))
    return up, ex and up


def check_text(text, ours, tol=TOL):
    """Read `text` with Qiskit and compare with `ours` (our reading of the same text).
    -> dict(agree, phase_agree, method, reader, why).  agree=False also when the comparison is impossible."""
    res = dict(agree=False, phase_agree=False, method=None, reader=None, why=None)
    try:
        qc, res['reader'] = qiskit_read(text)
    except Exception as e:  # noqa: BLE001 -- any failure of the standard reader means "not confirmed"
        res['why'] = 'the standard reader cannot read it: %s: %s' % (type(e).__name__, str(e)[:200])
        return res
    try:
        flat = flatten(qc)
        theirs = from_qiskit_circ(flat, snap=False, terminal_measure='keep')
    except Exception as e:  # noqa: BLE001
        res['why'] = 'cannot convert the standard reading: %s: %s' % (type(e).__name__, str(e)[:200])
        return res
    if theirs.n != ours.n or list(theirs.measures) != list(ours.measures):
        res['why'] = 'different qubits or measurements in the standard reading'
        return res
    s = _structure(ours, theirs, tol)
    if s is not None:
        res.update(method='structure', agree=s[0], phase_agree=s[0] and s[1])
        if not s[0]:
            res['why'] = 'an angle differs in the standard reading'
        return res
    if ours.n > MAX_DENSE:
        res['why'] = 'gate structure differs and %d qubits are too many for a matrix check' % ours.n
        return res
    try:
        up, ex = _dense(ours, flat)
    except Exception as e:  # noqa: BLE001
        res['why'] = 'matrix check failed: %s: %s' % (type(e).__name__, str(e)[:200])
        return res
    res.update(method='operator', agree=up, phase_agree=ex)
    if not up:
        res['why'] = 'the matrices of the two readings differ'
    return res
