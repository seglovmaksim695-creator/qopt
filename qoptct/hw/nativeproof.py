# SPDX-License-Identifier: Apache-2.0
"""E6: exact texts of a (reference, compiled) pair for the symbolic prover ``qoptct.rot.epsilon.check_texts``.

HW3 wrote both circuits with ``transpile(basis_gates=[u, cx, swap])`` + ``qiskit.qasm2.dumps``.  Two steps of that route were
not covered by the bound (E6 finding, see work/E6/HOLES.md):
  * ``qasm2.dumps`` prints a float that is within about 1e-11 of a fraction of pi as that fraction (rz(pi/2 + 2e-12) is written
    ``pi/2``): the angle changes and nothing is added to the bound;
  * the basis translation itself (ECR, sx, ... -> u) is float arithmetic of Qiskit, trusted.
Here nothing is translated by Qiskit:
  * every gate is read by its EXACT library class (``std_name``; other instructions of the REFERENCE are replaced by their Qiskit
    definitions, other instructions of the COMPILED circuit are refused) and written under its own name with the exact double
    of every angle (``repr``), by ``qoptct.rot.qasm.dumps(exact=True)``;
  * ``ECRGate`` (exact class) is written as the Clifford circuit  s a; sx b; cx a, b; x a;  and the distance between the ECR
    matrix and this circuit (zero in exact arithmetic) is bounded rigorously by :func:`qoptct.hw.dense.dense_bound` (about 1e-15)
    and ADDED to the bound once per ECR gate;
  * a 1-qubit run rz/sx/x whose angles are not fractions of pi but whose matrix is a Clifford+T matrix (Qiskit's 1-qubit
    resynthesis writes  H T H ...  as rz(a) sx rz(b) sx rz(c) with a, b, c that are no fractions of pi) is replaced by a
    Clifford+T word; the distance between the run and the word is bounded by interval arithmetic on integers
    (``qoptct.rot.blockcert.block_bound``) and ADDED to the bound.
The caller subtracts the added bounds from eps before it asks ``check_texts``.
"""
from fractions import Fraction

from qiskit import QuantumCircuit

from ..rot.qasm import _special_kind as _kind, dumps, expand_custom, from_qiskit_circ, std_name

__all__ = ["NativeRefused", "ecr_clifford", "ecr_bound", "exact_texts"]

_NATIVE = {"rz", "sx", "x", "cx", "cz", "id"}     # library gates accepted in a compiled circuit (plus ECRGate)
_ECR = {}


class NativeRefused(ValueError):
    pass


def ecr_clifford():
    """the Clifford circuit that equals ECR(0, 1) up to a global phase: s 0; sx 1; cx 0, 1; x 0"""
    c = QuantumCircuit(2)
    c.s(0)
    c.sx(1)
    c.cx(0, 1)
    c.x(0)
    return c


def ecr_bound():
    """Fraction >= min_phi || ECR - e^{i phi} (s; sx; cx; x) ||_op, by the dense rigorous bound (2 qubits).  The true value is 0;
    the number returned is the rounding bound of that computation (about 1e-15).  RuntimeError if it is not tiny."""
    if "b" not in _ECR:
        from qiskit.circuit.library import ECRGate
        from .dense import dense_bound
        a = QuantumCircuit(2)
        a.append(ECRGate(), [0, 1])
        b = dense_bound(a, ecr_clifford(), [0, 1], [0, 1])["bound"]
        if b > Fraction(1, 10 ** 13):
            raise RuntimeError("ECRGate is not the Clifford circuit s; sx; cx; x (bound %g)" % float(b))
        _ECR["b"] = b
    return _ECR["b"]


def _ecr_class():
    from qiskit.circuit.library import ECRGate
    return ECRGate


def native_exact(comp):
    """compiled circuit (compact qubits) -> (circuit of library gates only, Fraction bound added by the ECR rewriting).
    NativeRefused on any instruction that is not an exact library class (std_name) or exactly ECRGate: a user gate is refused."""
    ECR = _ecr_class()
    out = QuantumCircuit(comp.num_qubits)
    extra = Fraction(0)
    for ins in comp.data:
        op = ins.operation
        kind = _kind(op)
        if kind in ("barrier", "delay", "global_phase"):
            continue
        if kind is not None or ins.clbits or getattr(op, "condition", None) is not None:
            raise NativeRefused("unsupported instruction %s" % op.name)
        qs = [comp.find_bit(q).index for q in ins.qubits]
        if getattr(op, "base_class", type(op)) is ECR and not op.params:
            a, b = qs
            out.s(a)
            out.sx(b)
            out.cx(a, b)
            out.x(a)
            extra += ecr_bound()
            continue
        nm = std_name(op)
        if nm is None:      # any exact library class is read exactly (after the merge with U2: not only the native gates)
            raise NativeRefused("not a library gate: %s" % op.name)
        out.append(op, qs)
    return out, extra


def exact_text(qc):
    """library-gate circuit -> OpenQASM 2 text with the exact double of every angle (no rounding, no recognition of fractions of pi)"""
    return dumps(from_qiskit_circ(qc, snap=False), version=2, exact=True)


PAIR_TOL = 1e-11


def tie_angles(circ):
    """rot Circ (exact double angles) -> (Circ, Fraction bound, number of angles tied).

    A 2-qubit block resynthesis leaves pairs such as rz(a) before a control and rz(q pi/4 - a) after it, with a generic double a:
    the two doubles are related only up to rounding, so the exact difference is a tiny number instead of a fraction of pi and the
    symbolic prover cannot merge them.  Here every rz angle x that is no multiple of pi/4 is compared with the earlier such angles
    x0 (representatives): if |x - (s x0 + q pi/4)| < PAIR_TOL for a sign s and an integer q, the gate is rewritten to the exact
    angle s x0 + q pi/4.  Cost: an rz whose angle moves by d changes the circuit by at most |d| / 2 in operator norm up to a global
    phase; |d| itself (an exact rational upper bound, pi enclosed by rationals) is added to the bound returned."""
    import math
    from ..rot.angle import Ang
    from ..rot.rigorous import PI_HI, PI_LO
    from ..rot.qasm import Circ
    q4 = math.pi / 4
    reps = []
    gates = []
    total = Fraction(0)
    tied = 0
    for name, qs, angs in circ.gates:
        if name == "rz" and len(angs) == 1 and set(angs[0].c) == {"rad"}:
            xf = angs[0].c["rad"]
            x = float(xf)
            r = x / q4
            if abs(r - round(r)) * q4 >= 1e-9:
                hit = None
                for x0f, x0 in reps:
                    for s in (1, -1):
                        t = (x - s * x0) / q4
                        k = round(t)
                        if abs(t - k) * q4 < PAIR_TOL:
                            hit = (x0f, s, k)
                            break
                    if hit:
                        break
                if hit is None:
                    reps.append((xf, x))
                else:
                    x0f, s, k = hit
                    v = xf - s * x0f
                    kq = Fraction(k, 4)
                    d = max(abs(v - kq * PI_LO), abs(v - kq * PI_HI))
                    if d > 0:
                        c = {"rad": s * x0f}
                        if k:
                            c["pi"] = kq
                        angs = (Ang(c),)
                        total += d
                        tied += 1
        gates.append((name, qs, angs))
    return Circ(circ.n, gates, circ.gphase, circ.params, circ.measures, circ.ncl, circ.rec), total, tied


def exact_texts(A, B, words=True, info=None):
    """(reference A, compiled B) of ``formal.build_pair`` -> (text of A, text of B, Fraction extra bound).  See the module doc.
    Raises NativeRefused / qoptct.rot Unsupported when a circuit cannot be read exactly."""
    A2 = expand_custom(A)
    B2, extra = native_exact(B)
    if words:
        from .runs import rewrite_runs
        B2, more, nrun = rewrite_runs(B2)
        extra += more
        if info is not None:
            info["runs_rewritten"] = nrun
    # U2: both texts come from qoptct.easy.exact_text, which accepts a text only if Qiskit reads it back as the same instruction
    # list bit for bit (it raises otherwise: no proof).  A2 is the reference, B2 the compiled circuit after the rewritings above
    # (their cost is in ``extra``).
    from ..easy import exact_text as readback_text
    ta = readback_text(A2)[0]
    tb = readback_text(B2)[0]
    if words:
        # tie_angles writes angles such as  x0 - pi/2  (an expression, no single double), so the tied text cannot be a bit-for-bit
        # image of a Qiskit circuit; it is derived from the read-back-checked text tb, every change is charged to ``extra``, and
        # check_texts adds the discrepancy between our reading and Qiskit's reading of the final text.  Nothing tied: tb is used.
        from ..rot.qasm import loads
        cb, more, ntie = tie_angles(loads(tb, snap=False))
        if ntie:
            extra += more
            tb = dumps(cb, version=2, exact=True)
        if info is not None:
            info["angles_tied"] = ntie
    if info is not None:
        info["extra_bound"] = float(extra)
    return ta, tb, extra
