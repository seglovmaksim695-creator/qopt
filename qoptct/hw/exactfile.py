"""FIX9 (AUD9-H2): write a compiled circuit as an OpenQASM 3 FILE that is the circuit that was verified.

``qiskit.qasm3.dumps`` prints every angle that is within 1e-9 of a "nice" fraction of pi as that fraction (rz(pi/4 + 9e-10) is
written ``rz(pi/4)``, rz(1e-10) is written ``rz(0)``), so the file on disk was not the circuit in memory that the label was
about (8 such angles: true distance 3.6e-9 under the label "proved within 1e-9").

:func:`exact_qasm3` returns a text only if Qiskit's own reader (``qiskit.qasm3.loads``) reads it back as the same list of
instructions: same exact gate classes, same wires, every angle the same double bit for bit.  First the text of Qiskit's exporter
is tried (so ordinary circuits get the same file as before); if it does not read back exactly, the instruction lines are written
here with every double digit for digit (``repr``: the shortest decimal text that reads back as the same double) and read back
again.  If neither text reads back exactly there is no file: :class:`ExactFileError` (never a silent difference).

What "the same instruction" means (:func:`same_circuit`), with ``a`` the circuit in memory and ``b`` the reading of the text:
  * barrier / measure: the same exact class and wires; any other special instruction (reset, delay, global-phase gate) -> no;
  * a gate: the same class of qiskit.circuit.library.standard_gates, the same control state, the same wires, bit-identical angles;
  * ``id``: the reader has no identity class and reads ``id`` as ``U(0, 0, 0)``, which is the identity matrix exactly: accepted;
  * a standard gate without parameters that is not in ``stdgates.inc`` (ECR): the exporter writes a ``gate`` definition into the
    file; accepted only if the definition read from the file is, by these same rules, the definition of the Qiskit class.
The global phase of the circuit is not written (every label of qoptct is "up to a global phase").
"""
import struct

from ..rot.qasm import _special_kind, is_standard_gate_class

# names of stdgates.inc as Qiskit's reader knows them; a wrong entry cannot give a wrong file: the text is read back and compared
_STD3 = frozenset('p x y z h s sdg t tdg sx rx ry rz cx cy cz cp crx cry crz ch swap ccx cswap cu id u1 u2 u3'.split())


class ExactFileError(ValueError):
    """The circuit cannot be written as OpenQASM 3 text that Qiskit reads back as exactly the same instructions."""


def _bits(x):
    """The 8 bytes of a numeric parameter as a double; TypeError for anything that is not a plain number."""
    from qiskit.circuit import ParameterExpression
    if isinstance(x, ParameterExpression):
        if x.parameters:
            raise TypeError('free parameter')
        x = x.numeric()
    if isinstance(x, bool) or isinstance(x, complex):
        raise TypeError('not a real number')
    return struct.pack('<d', float(x))


def _base(op):
    return getattr(op, 'base_class', type(op))


def _same_ops(a, b, depth):
    if depth > 8:
        return 'gate definitions nested too deep'
    da, db = list(a.data), list(b.data)
    if len(da) != len(db):
        return 'different number of instructions (%d, %d)' % (len(da), len(db))
    from qiskit.circuit import Gate
    from qiskit.circuit.library import IGate, UGate
    for k, (x, y) in enumerate(zip(da, db)):
        ox, oy = x.operation, y.operation
        if [a.find_bit(q).index for q in x.qubits] != [b.find_bit(q).index for q in y.qubits] \
                or [a.find_bit(c).index for c in x.clbits] != [b.find_bit(c).index for c in y.clbits]:
            return 'instruction %d (%s): wires differ' % (k, ox.name)
        if getattr(ox, 'condition', None) is not None or getattr(oy, 'condition', None) is not None:
            return 'instruction %d (%s): classical condition' % (k, ox.name)
        kx, ky = _special_kind(ox), _special_kind(oy)
        if kx is not None or ky is not None:
            if kx != ky or kx not in ('barrier', 'measure'):
                return 'instruction %d: %s' % (k, kx or ox.name)
            continue
        if not is_standard_gate_class(ox):
            return 'instruction %d: %s is not a standard gate class' % (k, ox.name)
        try:
            px, py = [_bits(p) for p in ox.params], [_bits(p) for p in oy.params]
        except (TypeError, ValueError) as e:
            return 'instruction %d (%s): non-numeric parameter (%s)' % (k, ox.name, e)
        cx, cy = _base(ox), _base(oy)
        if cx is cy:
            if getattr(ox, 'ctrl_state', None) != getattr(oy, 'ctrl_state', None):
                return 'instruction %d (%s): control state differs' % (k, ox.name)
            if px != py:
                return 'instruction %d (%s): an angle is not read back bit for bit (%r, %r)' % (k, ox.name, ox.params, oy.params)
            continue
        if cx is IGate and cy is UGate and not px and len(py) == 3 and all(float(p) == 0.0 for p in oy.params):
            continue                                    # U(0, 0, 0) is the identity matrix exactly
        if type(oy) is Gate and not px and not py and oy.name == ox.name and ox.num_qubits == oy.num_qubits \
                and getattr(ox, 'ctrl_state', None) in (None, (1 << getattr(ox, 'num_ctrl_qubits', 0)) - 1):
            dx, dy = ox.definition, oy.definition       # a gate the exporter defines in the file (ECR)
            if dx is None or dy is None:
                return 'instruction %d (%s): no definition' % (k, ox.name)
            why = _same_ops(dx, dy, depth + 1)
            if why is not None:
                return 'instruction %d (%s): its definition in the file differs: %s' % (k, ox.name, why)
            continue
        return 'instruction %d: gate class differs (%s, read back as %s)' % (k, ox.name, oy.name)
    return None


def same_circuit(a, b):
    """Is `b` (Qiskit's reading of a written text) the circuit `a` instruction for instruction (see the module doc)?
    -> None if yes, else a short reason."""
    if a.num_qubits != b.num_qubits or a.num_clbits != b.num_clbits:
        return 'different registers'
    try:
        return _same_ops(a, b, 0)
    except Exception as e:       # anything unexpected is a difference, never an agreement
        return 'cannot compare: %s: %s' % (type(e).__name__, str(e)[:120])


def _read_back(circ, text):
    from qiskit import qasm3
    try:
        back = qasm3.loads(text)
    except Exception as e:
        return 'Qiskit does not read the written text: %s: %s' % (type(e).__name__, str(e).strip()[:120])
    return same_circuit(circ, back)


def _own_text(circ, exporter_text):
    """OpenQASM 3 text of `circ` with every angle digit for digit; the header (version, include, the gate definitions of gates
    outside stdgates.inc) is taken from the exporter's text.  ExactFileError if an instruction cannot be written."""
    from qiskit.circuit.library import UGate
    from ..easy import _NoExactText, _fmt_angle
    lines = exporter_text.split('\n')
    if len(lines) < 2 or not lines[0].startswith('OPENQASM 3') or not lines[1].startswith('include "stdgates.inc"'):
        raise ExactFileError('unexpected header in the text of the exporter')
    head, i = lines[:2], 2
    while i < len(lines) and lines[i].startswith('gate '):      # the gate definitions (each ends with a line "}")
        j = next((j for j in range(i, len(lines)) if lines[j] == '}'), None)
        if j is None:
            raise ExactFileError('unexpected gate definition in the text of the exporter')
        head += lines[i:j + 1]
        i = j + 1
    # the registers are declared here: one qubit register for all qubits of the circuit (the exporter writes physical qubits
    # `$k` without a declaration for a circuit with a layout), one bit register for all classical bits
    defined = {l.split()[1].split('(')[0] for l in head if l.startswith('gate ') and len(l.split()) > 1}
    out = list(head)
    if circ.num_clbits:
        out.append('bit[%d] c;' % circ.num_clbits)
    out.append('qubit[%d] q;' % circ.num_qubits)
    for ins in circ.data:
        op = ins.operation
        kind = _special_kind(op)
        qs = ', '.join('q[%d]' % circ.find_bit(q).index for q in ins.qubits)
        if kind == 'barrier':
            out.append('barrier %s;' % qs)
            continue
        if kind == 'measure':
            out.append('c[%d] = measure %s;' % (circ.find_bit(ins.clbits[0]).index, qs))
            continue
        if kind is not None or ins.clbits or getattr(op, 'condition', None) is not None or not is_standard_gate_class(op):
            raise ExactFileError('instruction %s cannot be written exactly' % (kind or op.name))
        name = 'U' if _base(op) is UGate else op.name
        if name != 'U' and name not in _STD3 and name not in defined:
            raise ExactFileError('gate %s has no name in stdgates.inc' % op.name)
        try:
            prm = ('(' + ', '.join(_fmt_angle(p) for p in op.params) + ')') if op.params else ''
        except _NoExactText as e:
            raise ExactFileError('gate %s: %s' % (op.name, e)) from None
        out.append('%s%s %s;' % (name, prm, qs))
    return '\n'.join(out) + '\n'


def exact_qasm3(circ):
    """-> (OpenQASM 3 text, writer) where Qiskit reads the text back as exactly `circ` (see the module doc); writer is
    'qiskit.qasm3.dumps' (the exporter's text was exact) or 'exact writer' (it was not: angles written digit for digit).
    ExactFileError if no such text could be made: the caller must not write a file under a label about `circ`."""
    from qiskit import qasm3
    try:
        text = qasm3.dumps(circ)
    except Exception as e:
        raise ExactFileError('Qiskit cannot export the circuit: %s: %s' % (type(e).__name__, str(e).strip()[:120])) from None
    why = _read_back(circ, text)
    if why is None:
        return text, 'qiskit.qasm3.dumps'
    own = _own_text(circ, text)
    why2 = _read_back(circ, own)
    if why2 is None:
        return own, 'exact writer'
    raise ExactFileError('the written file would not be the verified circuit (%s)' % why2)
