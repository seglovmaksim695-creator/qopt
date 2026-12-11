# SPDX-License-Identifier: Apache-2.0
"""The one gate of STANDARD reading (FIX2) for every qoptct command that reads OpenQASM text and may answer PROVED:
`qoptct rot fold` (qoptct.rot.stdcheck), `qoptct dyadic prove` (qoptct.dyadic.circuit.parse_qasm),
`qoptct prove` / qoptct.verify.prove and `qoptct kprove` (qoptct.verify).

A proof is made on OUR reading of a file.  It says something about the file only if a standard reader sees the same
circuit.  `check(text, ours)` therefore
  1. scans every angle expression of the text (`scan_angles`): a number or an intermediate value of magnitude
     > 2**20, any function call (sin, cos, sqrt, ...), division by pi or by a parameter, `%`, non-integer powers,
     unknown names -> refused (there the exact value and the float of a standard reader may differ by more than
     rounding, and no tolerance can tell which one the author meant);
  2. reads the text with Qiskit (qiskit.qasm3 / qiskit.qasm2 with the legacy qelib1); a file that Qiskit cannot read is
     refused.  Only for the angle-free subset of qoptct.verify (conditions such as `c[0] ^ c[1] && c[2]`, which the
     Qiskit importer does not read) the reference parser of the OpenQASM project (package openqasm3, the parser that
     Qiskit's own importer is built on) is used instead, with the operator precedence of the standard;
  3. compares both readings: the same sequence of primitives (h, x, cx, swap, phase of a product of wires, global phase;
     qoptct.rot.circuit.expand of the same gate tables) on the same wires, measurements and conditions; every angle
     with an ABSOLUTE tolerance for the whole circuit (the sum over all angles of the differences, modulo 2*pi,
     must be <= ANGLE_TOL radians; the differences are computed exactly, not in floats).
     If the structures differ: matrices (Qiskit Operator) at most MAX_DENSE qubits, unitary programs only.
     Anything else is "not confirmed".
The answer is a dict(agree, phase_agree, method, reader, why).  agree=False means: the command must not answer PROVED.
"""
import math
import re
from fractions import Fraction

__all__ = ['Refused', 'Program', 'scan_angles', 'qiskit_read', 'flatten', 'check', 'from_rot', 'from_dyadic',
           'from_verify', 'LIMIT', 'ANGLE_TOL', 'MAX_DENSE', 'DENSE_ATOL', 'angle_diff', 'angle_close']

LIMIT = 1 << 20          # largest magnitude of a number or an intermediate value in an angle expression
ANGLE_TOL = 1e-9         # absolute tolerance (radians) for the WHOLE circuit: sum over all angles of |our exact
                         # angle - the float of the standard reader| (FIX3, AUD3 H7; it was per angle)
MAX_DENSE = 10           # matrix comparison only up to this many qubits
DENSE_ATOL = 1e-9        # matrix comparison: operator (spectral) norm of the difference (FIX4; was per entry)
_PI = Fraction('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798')
_TWO_PI = 2 * _PI


class Refused(ValueError):
    """The standard reading does not confirm ours (the reason is the message)."""


# ============================================================================================ 1. angle expressions
_TOK = re.compile(r'\s*(?:(?P<num>(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?)(?![\w.])|(?P<name>[^\W\d]\w*)'
                  r'|(?P<op>\*\*|->|==|!=|<=|>=|&&|\|\||<<|>>|[-+*/%^(){}\[\];,=<>!~&|@:"\'.$#]))', re.U)
_CONSTS = {'pi': math.pi, 'π': math.pi, 'tau': 2 * math.pi, 'τ': 2 * math.pi, 'euler': math.e,
           'ℇ': math.e}
_PI_NAMES = {'pi', 'π', 'tau', 'τ'}
_SKIP_PARENS = {'if', 'while', 'for', 'switch'}
_REFUSE_PARENS = {'def', 'defcal', 'extern', 'float', 'int', 'uint', 'angle', 'bit', 'bool', 'complex', 'duration',
                  'stretch', 'array', 'delay', 'box', 'durationof', 'sizeof', 'return'}
_DECL_PARENS = {'gate', 'opaque'}


def strip_comments(text):
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
    return re.sub(r'//[^\n]*', '', text)


def _tokens(text):
    s = strip_comments(text)
    out, pos = [], 0
    while pos < len(s):
        if s[pos:].strip() == '':
            break
        m = _TOK.match(s, pos)
        if not m or m.end() == pos:
            raise Refused('the angle scan cannot read the text near %r' % s[pos:pos + 30].strip())
        kind = m.lastgroup
        out.append((kind, m.group(kind)))
        pos = m.end()
    return out


def _match(toks, i, o='(', c=')'):
    """index of the token that closes toks[i] == o."""
    d = 0
    for j in range(i, len(toks)):
        if toks[j][1] == o:
            d += 1
        elif toks[j][1] == c:
            d -= 1
            if d == 0:
                return j
    raise Refused('unbalanced %s%s in the text' % (o, c))


class _V:
    """Bound on |value| of an expression node; its float value when constant; whether it contains pi / a parameter."""
    __slots__ = ('bound', 'const', 'pi', 'par')

    def __init__(self, bound, const=None, pi=False, par=False):
        if not bound <= LIMIT:      # also catches inf / nan
            raise Refused('a number or an intermediate value of magnitude > 2^20 in an angle expression '
                          '(the exact value and the float of a standard reader may differ by more than rounding)')
        self.bound, self.const, self.pi, self.par = bound, const, pi, par


def _eval(toks, names, version):
    """Bound analysis of one angle expression (list of tokens).  names: parameter name -> bound."""
    pos = [0]

    def peek():
        return toks[pos[0]][1] if pos[0] < len(toks) else None

    def eat():
        pos[0] += 1
        return toks[pos[0] - 1]

    def expr():
        a = term()
        while peek() in ('+', '-'):
            op = eat()[1]
            b = term()
            c = None if a.const is None or b.const is None else (a.const + b.const if op == '+' else a.const - b.const)
            a = _V(a.bound + b.bound, c, a.pi or b.pi, a.par or b.par)
        return a

    def term():
        a = unary()
        while peek() in ('*', '/', '%'):
            op = eat()[1]
            b = unary()
            if op == '%':
                raise Refused('`%` in an angle expression')
            if op == '*':
                c = None if a.const is None or b.const is None else a.const * b.const
                a = _V(a.bound * b.bound, c, a.pi or b.pi, a.par or b.par)
                continue
            if b.par:
                raise Refused('division by a parameter in an angle expression')
            if b.pi:
                raise Refused('division by pi in an angle expression (not a linear multiple of pi)')
            if not b.const or abs(b.const) < 1.0 / LIMIT:
                raise Refused('division by zero or by a tiny number in an angle expression')
            c = None if a.const is None else a.const / b.const
            a = _V(a.bound / abs(b.const), c, a.pi, a.par)
        return a

    def unary():
        if peek() in ('-', '+'):
            op = eat()[1]
            a = unary()
            return _V(a.bound, None if a.const is None else (-a.const if op == '-' else a.const), a.pi, a.par)
        return power()

    def power():
        a = atom()
        if peek() in ('**', '^'):
            op = eat()[1]
            if op == '^' and version >= 3:
                raise Refused('`^` in an OpenQASM 3 angle expression (XOR, not a power)')
            b = unary()
            if a.par or b.par or a.const is None or b.const is None:
                raise Refused('power of a parameter in an angle expression')
            if not float(b.const).is_integer() or abs(b.const) > 64:
                raise Refused('non-integer power in an angle expression (not exactly computable)')
            try:
                c = float(a.const) ** int(b.const)
            except (OverflowError, ZeroDivisionError):
                raise Refused('power out of range in an angle expression') from None
            return _V(abs(c), c, a.pi or b.pi, False)
        return a

    def atom():
        t = eat() if pos[0] < len(toks) else (None, None)
        kind, v = t
        if kind == 'num':
            x = float(v)
            return _V(abs(x), x)
        if kind == 'name':
            if peek() == '(':
                raise Refused('function %s(...) in an angle expression (not exactly computable)' % v)
            if v in _CONSTS:
                return _V(_CONSTS[v], _CONSTS[v], v in _PI_NAMES)
            if v in names:
                return _V(names[v], None, False, True)
            raise Refused('unknown name %r in an angle expression' % v)
        if v == '(':
            a = expr()
            if peek() != ')':
                raise Refused('cannot read an angle expression')
            eat()
            return a
        raise Refused('cannot read an angle expression near %r' % (v,))

    r = expr()
    if pos[0] != len(toks):
        raise Refused('cannot read an angle expression (trailing %r)' % (toks[pos[0]][1],))
    return r


def _split_commas(toks):
    out, cur, d = [], [], 0
    for t in toks:
        if t[1] in ('(', '['):
            d += 1
        elif t[1] in (')', ']'):
            d -= 1
        if t[1] == ',' and d == 0:
            out.append(cur)
            cur = []
        else:
            cur.append(t)
    out.append(cur)
    return out


def scan_angles(text):
    """Raise Refused if an angle expression of `text` is outside what is read the same way exactly and in floats
    (see the module docstring).  Returns the number of angle expressions checked."""
    toks = _tokens(text)
    version = 2
    if len(toks) > 1 and toks[0][1] == 'OPENQASM' and toks[1][0] == 'num':
        version = 3 if float(toks[1][1]) >= 3 else 2
    inputs, defined = set(), set()
    exprs = []          # (tokens, parameter names in scope, called gate)
    scope, body_end = (), -1
    i = 0
    while i < len(toks):
        kind, v = toks[i]
        if i > body_end:
            scope = ()
        if kind == 'name' and v == 'input':
            j = i + 1
            while j < len(toks) and toks[j][1] != ';':
                j += 1
            if j - 1 > i and toks[j - 1][0] == 'name':
                inputs.add(toks[j - 1][1])
            i = j + 1
            continue
        if kind == 'name' and v in _DECL_PARENS:
            j = i + 2
            params = ()
            if j < len(toks) and toks[j][1] == '(':
                k = _match(toks, j)
                params = tuple(t[1] for t in toks[j + 1:k] if t[0] == 'name')
                j = k + 1
            if v == 'gate':
                defined.add(toks[i + 1][1] if i + 1 < len(toks) else '')
                while j < len(toks) and toks[j][1] != '{':
                    j += 1
                if j >= len(toks):
                    raise Refused('cannot read a gate definition')
                scope, body_end = params, _match(toks, j, '{', '}')
                i = j + 1
            else:
                i = j
            continue

        if v == '(':
            prev = toks[i - 1] if i else (None, None)
            k = _match(toks, i)
            if prev[0] == 'name' and prev[1] in _SKIP_PARENS:
                i = k + 1               # a classical condition, not an angle
                continue
            if prev[0] != 'name' or prev[1] in _REFUSE_PARENS:
                raise Refused('parenthesis after %r: not a gate call the angle scan can read' % (prev[1],))
            for a in _split_commas(toks[i + 1:k]):
                if not a:
                    raise Refused('empty argument in %s(...)' % prev[1])
                exprs.append((a, scope, prev[1]))
            i = k + 1
            continue
        i += 1
    # parameters of gate definitions: bound = largest bound of any argument of a call of a DEFINED gate (iterated to a
    # fixed point: a body may pass expressions of its parameters on to another defined gate)
    P = 1.0
    for _ in range(12):
        top = 1.0
        for a, sc, callee in exprs:
            names = {nm: P for nm in sc}
            for nm in inputs:
                names.setdefault(nm, 1.0)
            b = _eval(a, names, version).bound
            if callee in defined:
                top = max(top, b)
        if top <= P:
            return len(exprs)
        P = top
    raise Refused('angle bounds of nested gate definitions do not settle')


# ============================================================================================ 2. the standard reading
_Q3 = {}


def loads3(text):
    """qiskit.qasm3.loads(text), memoised on the exact text (S7: the same input / output text is parsed by the standard
    reader check and again for counting; the ANTLR parse takes seconds on thousands of lines).  Every call returns its
    own copy; a failure is never stored."""
    from qiskit import qasm3
    qc = _Q3.get(text)
    if qc is None:
        qc = qasm3.loads(text)
        if len(_Q3) >= 4:
            _Q3.clear()
        _Q3[text] = qc
    return qc.copy()


def qiskit_read(text):
    """OpenQASM 2 / 3 text -> (QuantumCircuit, reader name).  Raises whatever Qiskit raises."""
    import qiskit
    from qiskit import qasm2, qasm3
    head = strip_comments(text).lstrip()
    if head.startswith('OPENQASM 3'):
        return loads3(text), 'qiskit.qasm3 (qiskit %s)' % qiskit.__version__
    return (qasm2.loads(text, include_path=qasm2.LEGACY_INCLUDE_PATH,
                        custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS),
            'qiskit.qasm2 legacy qelib1 (qiskit %s)' % qiskit.__version__)


def _std_class(op):
    """-> our gate name if op is EXACTLY a library gate of the qoptct.rot tables (exact class, default ctrl_state);
    a user gate that merely has a standard name, e.g. its own `gate rzz ...`, is not, else None."""
    from .rot.qasm import std_name
    return std_name(op)


def _kind(op):
    """barrier / measure / reset / delay / global_phase / if_else by EXACT class, never by the name of the instruction."""
    from .rot.qasm import _special_kind
    k = _special_kind(op)
    if k is None:
        from qiskit.circuit import IfElseOp
        if isinstance(op, IfElseOp) and getattr(op, 'base_class', type(op)) is IfElseOp:
            return 'if_else'
    return k


def flatten(qc):
    """QuantumCircuit -> equal QuantumCircuit made only of the gate classes of qoptct.rot.qasm.GATES (exact class),
    measure, barrier and global_phase; any other instruction is replaced by its definition (recursively)."""
    from qiskit import QuantumCircuit
    out = QuantumCircuit(qc.num_qubits, qc.num_clbits)
    out.global_phase = qc.global_phase

    def walk(circ, qmap, cmap, depth):
        if depth > 64:
            raise Refused('definitions nested too deep in the standard reading')
        for ins in circ.data:
            op = ins.operation
            qs = [qmap[circ.find_bit(q).index] for q in ins.qubits]
            cs = [cmap[circ.find_bit(c).index] for c in ins.clbits]
            if _kind(op) in ('measure', 'barrier', 'global_phase') or _std_class(op):
                out.append(op, [out.qubits[i] for i in qs], [out.clbits[i] for i in cs])
                continue
            d = getattr(op, 'definition', None)
            if d is None:
                raise Refused('the standard reader gives an instruction without definition: %s' % op.name)
            out.global_phase = out.global_phase + d.global_phase
            walk(d, qs, cs, depth + 1)
    walk(qc, list(range(qc.num_qubits)), list(range(qc.num_clbits)), 0)
    return out


def _prim_qubits(p):
    if p[0] in ('h', 'x'):
        return (p[1],)
    if p[0] in ('cx', 'swap'):
        return (p[1], p[2])
    if p[0] == 'ph':
        return tuple(p[1])
    return ()


class Program:
    """A reading in a common form: n qubits; events ('g', prim) | ('m', qubit, bit) | ('reset', qubit) |
    ('if', condition, prim) (condition: frozenset ANF over bits, see qoptct.verify._parse); the unconditional global
    phase separately (gph, an Ang).  A measurement is moved behind later primitives on other wires (they commute), so
    the order in which a text lists terminal measurements does not matter; nothing else is reordered."""

    def __init__(self, n):
        from .rot.angle import Ang
        self.n = n
        self.events = []
        self.gph = Ang()
        self.qk = None          # optional: a function () -> QuantumCircuit of our reading (for the matrix check)

    def prim(self, p, cond=None):
        if cond is None and p[0] == 'gph':
            self.gph = self.gph + p[1]
            return
        if cond is not None:
            self.events.append(('if', cond, p))
            return
        qs = set(_prim_qubits(p))
        k = len(self.events)
        while k > 0 and self.events[k - 1][0] == 'm' and self.events[k - 1][1] not in qs:
            k -= 1
        self.events.insert(k, ('g', p))

    def measure(self, q, c):
        self.events.append(('m', q, c))

    def reset(self, q):
        self.events.append(('reset', q))

    def unitary(self):
        """True if there is nothing but primitives followed by measurements."""
        seen_m = False
        for e in self.events:
            if e[0] == 'm':
                seen_m = True
            elif e[0] != 'g' or seen_m:
                return False
        return True


def _qk_cond(cond, circ, cmap):
    from .verify._parse import ONE
    if isinstance(cond, tuple) and len(cond) == 2:
        bit, val = cond
        try:
            idx = cmap[circ.find_bit(bit).index]
        except Exception:  # noqa: BLE001 -- a register condition
            raise Refused('a condition on a whole register in the standard reading') from None
        if hasattr(bit, 'size') or val not in (0, 1, True, False):
            raise Refused('a condition on a whole register in the standard reading')
        P = frozenset([1 << idx])
        return P if val else ONE ^ P
    raise Refused('a condition the gate does not compare: %r' % (cond,))


def from_qiskit(qc):
    """QuantumCircuit (as read by Qiskit) -> Program; library gates of the rot tables are expanded exactly as ours
    (angles: the exact value of Qiskit's float), any other gate through its definition."""
    from .rot.angle import Ang, from_qiskit_param
    from .rot.circuit import expand
    from .verify._parse import pmul
    P = Program(qc.num_qubits)

    def walk(circ, qmap, cmap, cond, depth):
        if depth > 64:
            raise Refused('definitions nested too deep in the standard reading')
        if circ.global_phase:
            P.prim(('gph', from_qiskit_param(circ.global_phase, False)), cond)
        for ins in circ.data:
            op = ins.operation
            qs = tuple(qmap[circ.find_bit(q).index] for q in ins.qubits)
            cs = [cmap[circ.find_bit(c).index] for c in ins.clbits]
            nm = _kind(op) or ('?' + op.name)
            if nm == 'barrier':
                continue
            if nm in ('measure', 'reset'):
                if cond is not None:
                    raise Refused('%s inside a condition in the standard reading' % nm)
                P.measure(qs[0], cs[0]) if nm == 'measure' else P.reset(qs[0])
                continue
            if nm == 'if_else':
                if len(op.blocks) > 1 and op.blocks[1] is not None and len(op.blocks[1].data):
                    raise Refused('an else branch in the standard reading')
                c2 = _qk_cond(op.condition, circ, cmap)
                walk(op.blocks[0], qs, cs, c2 if cond is None else pmul(cond, c2), depth + 1)
                continue
            if getattr(op, 'blocks', None) is not None or ins.clbits:
                raise Refused('control flow %s in the standard reading' % nm)
            if nm == 'global_phase':
                P.prim(('gph', from_qiskit_param(op.params[0], False)), cond)
                continue
            std = _std_class(op)
            if std:
                for p in expand(std, qs, [from_qiskit_param(x, False) for x in op.params]):
                    P.prim(p, cond)
                continue
            d = getattr(op, 'definition', None)
            if d is None:
                raise Refused('the standard reader gives an instruction without definition: %s' % nm)
            walk(d, qs, cs, cond, depth + 1)
    walk(qc, list(range(qc.num_qubits)), list(range(qc.num_clbits)), None, 0)
    return P


# angle-free gates of stdgates.inc (OpenQASM 3) with the same matrices in Qiskit and in the standard
_AST_GATES = {'x': 'x', 'y': 'y', 'z': 'z', 'h': 'h', 's': 's', 'sdg': 'sdg', 't': 't', 'tdg': 'tdg', 'sx': 'sx',
              'cx': 'cx', 'CX': 'cx', 'cy': 'cy', 'cz': 'cz', 'ch': 'ch', 'swap': 'swap', 'ccx': 'ccx',
              'cswap': 'cswap', 'id': 'id'}


def _ast_reader():
    import openqasm3
    return 'openqasm3 reference parser %s (angle-free subset)' % getattr(openqasm3, '__version__', '?')


def from_openqasm3_ast(text):
    """Angle-free OpenQASM 3 (qubit / bit registers, stdgates.inc gates without modifiers, measure, reset, barrier,
    if without else) read by the reference parser of the OpenQASM project -> Program.  Conditions are taken from the
    syntax tree, so the operator precedence is the one of the standard (`a ^ b & c` is `a ^ (b & c)`)."""
    import openqasm3
    from openqasm3 import ast
    from .rot.circuit import expand
    from .verify._parse import ONE, ZERO, pmul
    try:
        prog = openqasm3.parse(text)
    except Exception as e:  # noqa: BLE001
        raise Refused('the reference parser cannot read it: %s' % str(e)[:200]) from None
    if not str(prog.version or '').startswith('3'):
        raise Refused('the reference parser reading is used for OpenQASM 3 only')
    qregs, cregs, nq, nc, inc = {}, {}, [0], [0], [False]

    def ref(x, regs, what):
        if isinstance(x, ast.IndexedIdentifier) and x.name.name in regs and len(x.indices) == 1 \
                and isinstance(x.indices[0], list) and len(x.indices[0]) == 1 \
                and isinstance(x.indices[0][0], ast.IntegerLiteral):
            base, size = regs[x.name.name]
            k = x.indices[0][0].value
            if 0 <= k < size:
                return base + k
        if isinstance(x, ast.Identifier) and x.name in regs and regs[x.name][1] == 1:
            return regs[x.name][0]
        raise Refused('the reference reading cannot resolve a %s operand' % what)

    def cond(e):
        if isinstance(e, (ast.IndexedIdentifier, ast.Identifier)):
            return frozenset([1 << ref(e, cregs, 'bit')])
        if isinstance(e, ast.IndexExpression) and isinstance(e.collection, ast.Identifier):
            idx = e.index
            if isinstance(idx, list) and len(idx) == 1 and isinstance(idx[0], ast.IntegerLiteral):
                return cond(ast.IndexedIdentifier(e.collection, [[idx[0]]]))
        if isinstance(e, ast.BooleanLiteral):
            return ONE if e.value else ZERO
        if isinstance(e, ast.UnaryExpression) and e.op.name in ('!', '~'):
            return ONE ^ cond(e.expression)
        if isinstance(e, ast.BinaryExpression):
            a, b = cond(e.lhs), cond(e.rhs)
            if e.op.name == '^':
                return a ^ b
            if e.op.name in ('&', '&&'):
                return pmul(a, b)
            if e.op.name in ('|', '||'):
                return a ^ b ^ pmul(a, b)
        raise Refused('the reference reading does not compare the condition %s' % type(e).__name__)

    def stmt(s, P, c):
        if isinstance(s, ast.QuantumGate):
            nm = s.name.name
            if s.modifiers or s.arguments or nm not in _AST_GATES or not inc[0]:
                raise Refused('gate %s: not an angle-free stdgates.inc gate without modifiers' % nm)
            qs = tuple(ref(q, qregs, 'qubit') for q in s.qubits)
            if len(set(qs)) != len(qs):
                raise Refused('repeated qubit in %s' % nm)
            for p in expand(_AST_GATES[nm], qs, []):
                P.prim(p, c)
        elif isinstance(s, ast.BranchingStatement):
            if s.else_block:
                raise Refused('an else branch')
            c2 = cond(s.condition)
            for b in s.if_block:
                stmt(b, P, c2 if c is None else pmul(c, c2))
        elif isinstance(s, ast.QuantumBarrier):
            pass
        elif c is not None:
            raise Refused('%s inside a condition' % type(s).__name__)
        elif isinstance(s, ast.QuantumMeasurementStatement) and s.target is not None:
            P.measure(ref(s.measure.qubit, qregs, 'qubit'), ref(s.target, cregs, 'bit'))
        elif isinstance(s, ast.QuantumReset):
            P.reset(ref(s.qubits, qregs, 'qubit'))
        else:
            raise Refused('statement %s is outside the angle-free subset' % type(s).__name__)

    rest = []
    for s in prog.statements:
        if isinstance(s, ast.Include):
            if s.filename != 'stdgates.inc':
                raise Refused('include %s' % s.filename)
            inc[0] = True
        elif isinstance(s, ast.QubitDeclaration):
            size = 1 if s.size is None else s.size
            size = size.value if isinstance(size, ast.IntegerLiteral) else size
            if not isinstance(size, int) or s.qubit.name in qregs or rest:
                raise Refused('a qubit declaration the reference reading does not resolve')
            qregs[s.qubit.name] = (nq[0], size)
            nq[0] += size
        elif isinstance(s, ast.ClassicalDeclaration) and isinstance(s.type, ast.BitType) and s.init_expression is None:
            size = 1 if s.type.size is None else s.type.size
            size = size.value if isinstance(size, ast.IntegerLiteral) else size
            if not isinstance(size, int) or s.identifier.name in cregs or rest:
                raise Refused('a bit declaration the reference reading does not resolve')
            cregs[s.identifier.name] = (nc[0], size)
            nc[0] += size
        else:
            rest.append(s)
    P = Program(nq[0])
    for s in rest:
        stmt(s, P, None)
    return P


# ============================================================================================ 3. comparison
def angle_diff(A, B, periodic=True):
    """Exact size of the difference A - B (Ang): |constant part reduced modulo 2*pi (periodic)| plus the sum of
    |coefficient differences| of the parameters (Fraction, radians), or None when an opaque atom differs."""
    D = A - B
    if any(k.startswith('o:') for k in D.c):
        return None
    par = sum((abs(Fraction(v)) for k, v in D.c.items() if k not in ('pi', 'rad')), Fraction(0))
    val = D.c.get('pi', Fraction(0)) * _PI + D.c.get('rad', Fraction(0))
    if periodic:
        val -= round(val / _TWO_PI) * _TWO_PI
    return abs(val) + par


def angle_close(A, B, tol=ANGLE_TOL, periodic=True):
    """One angle: exact difference (angle_diff) compared ABSOLUTELY with tol.  -> True / False, or None when an
    opaque atom differs.  (The gate itself uses ONE tolerance for the whole circuit: _structure.)"""
    d = angle_diff(A, B, periodic)
    return None if d is None else d <= Fraction(tol)


def _prim_diff(a, b):
    """-> exact angle difference of two primitives (Fraction, 0 for angle-free equal ones), or None (different)."""
    if a[0] != b[0]:
        return None
    if a[0] == 'ph':
        if tuple(a[1]) != tuple(b[1]):
            return None
        return angle_diff(a[2], b[2])
    if a[0] == 'gph':
        return angle_diff(a[1], b[1])
    return Fraction(0) if a == b else None


def _structure(ours, theirs, tol):
    """-> (same up to the global phase, same global phase), or None when the structures differ.
    FIX3 (AUD3 H7): the tolerance is for the WHOLE circuit: the sum over all primitives of |our exact angle - the
    standard reader's angle| (and of the parameter coefficients) must be <= tol.  Every primitive is exp(i*angle*P)
    for a fixed P with |P| <= 1, so the two unitaries differ by at most that sum in operator norm."""
    if ours.n != theirs.n or len(ours.events) != len(theirs.events):
        return None
    total = Fraction(0)
    tol = Fraction(tol)
    for a, b in zip(ours.events, theirs.events):
        if a[0] != b[0]:
            return None
        if a[0] == 'g':
            r = _prim_diff(a[1], b[1])
        elif a[0] == 'if':
            r = None if a[1] != b[1] else _prim_diff(a[2], b[2])
        else:
            r = Fraction(0) if a == b else None
        if r is None:
            return None
        total += r
        if total > tol:
            return False, False, None
    ph = angle_diff(ours.gph, theirs.gph)
    return True, ph is not None and total + ph <= tol, total


def _unitary_part(qc):
    from qiskit import QuantumCircuit
    out = QuantumCircuit(qc.num_qubits)
    out.global_phase = qc.global_phase
    for ins in qc.data:
        if _kind(ins.operation) in ('measure', 'barrier'):
            continue
        out.append(ins.operation, [out.qubits[qc.find_bit(q).index] for q in ins.qubits])
    return out


def _program_circuit(P):
    """Program (unitary) -> parameterized QuantumCircuit of its primitives."""
    from qiskit.circuit import Parameter
    from .rot.circuit import to_qiskit
    prims = [e[1] for e in P.events if e[0] == 'g'] + ([('gph', P.gph)] if P.gph.c else [])
    atoms = set()
    for p in prims:
        A = p[2] if p[0] == 'ph' else p[1] if p[0] == 'gph' else None
        if A is not None:
            atoms |= {k for k in A.c if k not in ('pi', 'rad')}
    if any(not k.startswith('p:') for k in atoms):
        raise Refused('an opaque angle expression: no matrix check')
    return to_qiskit(P.n, prims, symbols={k: Parameter(k[2:]) for k in atoms})


def _norm_close(A, B, tol=None):
    """-> (equal up to a global phase, equal with the same global phase) for two square matrices: the operator
    (spectral, largest singular value) norm of the difference is <= tol (FIX4, AUD4 finding 4).  An element-wise
    tolerance lets the norm grow by up to a factor 2^n for n qubits (about 1e-6 at 10 qubits).  Up to the phase:
    B is multiplied by the unit number that is closest in the Frobenius norm (trace of B^dagger A); any phase
    that passes is a valid certificate, a worse phase only makes the check stricter."""
    import numpy as np
    tol = DENSE_ATOL if tol is None else tol
    A = np.asarray(A, dtype=complex)
    B = np.asarray(B, dtype=complex)
    if A.shape != B.shape or A.ndim != 2 or A.shape[0] != A.shape[1] or not (np.isfinite(A).all() and np.isfinite(B).all()):
        return False, False
    same = bool(np.linalg.norm(A - B, 2) <= tol)
    t = np.trace(B.conj().T @ A)
    if abs(t) < 0.5:       # unitary matrices equal up to a phase have |trace| = dimension
        return same, same
    ph = t / abs(t)
    up = bool(np.linalg.norm(A - ph * B, 2) <= tol)
    return up or same, same


def _dense(ours, theirs_qc, trials=3, seed=12345):
    """-> (same up to the global phase, same global phase, has parameters) by Qiskit Operator with random parameter values."""
    import random
    import numpy as np
    from qiskit.quantum_info import Operator
    a = _unitary_part(ours.qk() if ours.qk is not None else _program_circuit(ours))
    b = _unitary_part(theirs_qc)
    rng = random.Random(seed)
    up, ex = True, True
    for _ in range(trials if (a.parameters or b.parameters) else 1):
        names = sorted({p.name for p in a.parameters} | {p.name for p in b.parameters})
        val = {nm: rng.uniform(-math.pi, math.pi) for nm in names}
        A = Operator(a.assign_parameters({p: val[p.name] for p in a.parameters}) if a.parameters else a)
        B = Operator(b.assign_parameters({p: val[p.name] for p in b.parameters}) if b.parameters else b)
        # FIX3: no relative tolerance; FIX4: the tolerance is on the OPERATOR NORM of the difference, not per entry
        u1, e1 = _norm_close(A.data, B.data)
        up = up and u1
        ex = ex and e1
    return up, ex and up, bool(a.parameters or b.parameters)


def check(text, ours, tol=ANGLE_TOL, angle_free_fallback=False):
    """The gate.  text: the OpenQASM text; ours: our reading as a Program (from_rot / from_dyadic / from_verify), or a
    callable () -> Program (called after the angle scan).  angle_free_fallback: when Qiskit cannot read the text, read
    it with the reference parser (angle-free subset of qoptct.verify only).
    -> dict(agree, phase_agree, method, reader, why); agree=False whenever the reading is not confirmed."""
    res = dict(agree=False, phase_agree=False, method=None, reader=None, why=None, discrepancy=None)
    try:
        scan_angles(text)
        if callable(ours):
            ours = ours()
        qc = None
        try:
            qc, res['reader'] = qiskit_read(text)
            theirs = from_qiskit(qc)
        except Refused:
            raise
        except Exception as e:  # noqa: BLE001 -- any failure of the standard reader means "not confirmed"
            why = 'the standard reader cannot read it: %s: %s' % (type(e).__name__, str(e)[:200])
            if not angle_free_fallback:
                raise Refused(why) from None
            res['reader'] = _ast_reader() + '; ' + why
            qc = None
            theirs = from_openqasm3_ast(text)
        s = _structure(ours, theirs, tol)
        if s is not None:
            res.update(method='structure', agree=s[0], phase_agree=s[0] and s[1], discrepancy=s[2])
            if not s[0]:
                res['why'] = ('the angles differ in the standard reading (sum of the differences over the circuit > '
                              '%g rad)' % tol)
            return res
        if qc is None or not (ours.unitary() and theirs.unitary()):
            raise Refused('the standard reading has a different structure (measurements or conditions: no matrix '
                          'check)')
        mo = [e for e in ours.events if e[0] == 'm']
        if mo != [e for e in theirs.events if e[0] == 'm']:
            raise Refused('different measurements in the standard reading')
        if ours.n != theirs.n or ours.n > MAX_DENSE:
            raise Refused('gate structure differs and %d qubits are too many for a matrix check' % ours.n)
        up, ex, par = _dense(ours, flatten(qc))
        res.update(method='operator', agree=up, phase_agree=ex)
        # FIX5: the matrix comparison is the only evidence here: its tolerance is the bound; with free parameters
        # the matrices were only sampled, so there is no rigorous bound (None: the eps commands then refuse)
        if up and not par:
            res['discrepancy'] = Fraction(DENSE_ATOL)
        if not up:
            res['why'] = 'the matrices of the two readings differ'
        return res
    except Refused as e:
        res.update(agree=False, phase_agree=False, why=str(e))
        return res
    except Exception as e:  # noqa: BLE001 -- the gate never lets an error through as "confirmed"
        res.update(agree=False, phase_agree=False, why='standard-reading check failed: %s: %s'
                   % (type(e).__name__, str(e)[:200]))
        return res


# ============================================================================================ our readings -> Program
def from_rot(circ):
    """qoptct.rot.qasm.Circ (gates with exact angles, terminal measurements) -> Program."""
    from .rot.qasm import Circ, to_qiskit_circ
    n, prims = circ.prims()
    P = Program(n)
    for p in prims:
        P.prim(p)
    for q, c in circ.measures:
        P.measure(q, c)
    P.qk = lambda: to_qiskit_circ(Circ(circ.n, circ.gates, circ.gphase, circ.params))
    return P


_MC = {'mcx': ('x', 'cx', 'ccx'), 'mct': ('x', 'cx', 'ccx'), 'mcz': ('z', 'cz', 'ccz'),
       'mcp': ('p', 'cp', None), 'mcphase': ('p', 'cp', None), 'mcu1': ('p', 'cp', None)}


def from_dyadic(dc):
    """qoptct.dyadic.circuit.DCircuit (angles: exact multiples of pi) -> Program.  Gates with more controls than the
    rot tables have (mcx with 3+ controls, mcp with 2+, c3x, c4x) are refused (no structural comparison)."""
    from .rot.angle import Ang
    from .rot.circuit import expand
    P = Program(dc.n)
    for nm, qs, rs in dc.ops:
        angs = [Ang.pi(r) for r in rs]
        name = nm
        if nm in _MC:
            k = len(qs) - 1
            name = _MC[nm][k] if k < 3 else None
        elif nm in ('c3x', 'c4x'):
            name = None
        if name is None:
            raise Refused('gate %s on %d qubits: no structural comparison with the standard reading' % (nm, len(qs)))
        for p in expand(name, tuple(qs), angs):
            P.prim(p)
    if dc.gphase:
        P.prim(('gph', Ang.pi(dc.gphase)))
    return P



_VERIFY_NAMES = {'cnot': 'cx', 'toffoli': 'ccx'}
# gate names the path-sum prover of qoptct.verify reads (pathsum.PathSum.gate)
_VERIFY_KNOWN = {'x', 'cx', 'cnot', 'ccx', 'toffoli', 'mcx', 'z', 's', 'sdg', 't', 'tdg', 'cz', 'ccz', 'mcz', 'swap',
                 'h', 'y', 'id'}


def from_verify(N, nb, ops):
    """Reading of qoptct.verify._parse.parse_qasm_text (N, nb, ops) -> Program (the gates have no angles)."""
    from .rot.circuit import expand
    from .verify._parse import cond_poly
    P = Program(N)

    def prims(name, qs):
        if name not in _VERIFY_KNOWN:
            # the same words as the prover's own error, so `qoptct prove` still reports an input error (exit code 3)
            raise Refused('unsupported gate: %s' % name)
        name = _VERIFY_NAMES.get(name, name)
        if name in _MC:
            k = len(qs) - 1
            if k >= 3 or _MC[name][k] is None:
                raise Refused('%s on %d qubits: no structural comparison with the standard reading' % (name, len(qs)))
            name = _MC[name][k]
        return expand(name, tuple(qs), [])
    for op in ops:
        if op[0] == 'M':
            P.measure(op[1], op[2])
        elif op[0] == 'G' and op[1] == 'reset':
            P.reset(op[2][0])
        elif op[0] == 'G':
            for p in prims(op[1], op[2]):
                P.prim(p)
        else:
            c = cond_poly(op[1], lambda k: 1 << k)
            for name, qs in op[2]:
                for p in prims(name, qs):
                    P.prim(p, c)
    return P
