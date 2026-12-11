# SPDX-License-Identifier: Apache-2.0
"""OpenQASM 2 / 3 and Qiskit input and output with EXACT angles for qoptct.rot (step 0.10-1).

Gate-level form `Circ`: a flat list of (name, qubits, angles) with every angle an exact `Ang`
(linear form over pi, exact radians, parameters, opaque atoms; see angle.py).  The same form is read from
    OpenQASM 2 and 3 text   (`loads` / `read_qasm`)       and from a Qiskit QuantumCircuit (`from_qiskit_circ`)
and written to
    OpenQASM 2 / 3 text     (`dumps`)                      and to a Qiskit QuantumCircuit (`to_qiskit_circ`).
`Circ.prims()` gives the primitive form of circuit.py (the input of fold / sympath).

Reading rules (all recorded in `Circ.rec`, the "reading record"):
  * angle expressions are evaluated EXACTLY: integer and float literals are exact rationals (a float literal is its
    exact binary value), + - * / and integer powers of numbers stay exact; products and quotients of parameters, and
    functions of parameters, become one opaque atom; functions of plain numbers (sin, sqrt, ...) are evaluated in
    floating point and the float is kept exactly (counted in rec['n_func']);
  * the constant (radian) part of an angle is READ as pi*p/2^k when it lies within 32 ulp of such a value
    (|p| <= 2^20; the rule of qoptct.dyadic.circuit.recognise_float); every such reading is listed in
    rec['snapped'] (at most 50 entries) and counted in rec['n_float'], the largest deviation is rec['max_abs_dev'];
    snap=False keeps every constant exactly;
  * nothing else is guessed: a float that is not within 32 ulp of a dyadic multiple of pi stays an exact radian value.
Global phase convention: every gate means the Qiskit matrix of that name (rz(t) = diag(e^{-it/2}, e^{it/2}), ...).
Unsupported input (mid-circuit measurement, reset, if, loops, unknown gates, ...) raises Unsupported, never silence.
Writing: angles are printed as pi-expressions with exact rational coefficients and parameter expressions; a radian
constant is printed as the float with the same value when it IS a float (exact), otherwise as float(value) with the
difference added to the writer record (exact=True prints an exact sum of floats `(a + b)` or `n.0/d.0` with n, d <= 2**53,
never `n/d` of integer literals, which is INTEGER division in OpenQASM 3).
Number types (FIX1): OpenQASM 3 expressions are read by the types of the standard (integer literals are int, `/` of two
ints is integer division; a non-exact one is refused, see eval_expr); OpenQASM 2 is real arithmetic.  `ctrl @` over
U / u3 / u2 is refused (the stdgates.inc global phase of these gates becomes a controlled phase; Qiskit ignores it).
"""
import math
import re
from fractions import Fraction

from .angle import Ang, from_float, from_sympy
from .circuit import expand as _expand, Unsupported

__all__ = ['Circ', 'QasmError', 'Unsupported', 'loads', 'read_qasm', 'dumps', 'from_qiskit_circ', 'to_qiskit_circ',
           'prims_to_circ', 'ang_to_str', 'GATES']


class QasmError(ValueError):
    """Syntax error or inconsistent input (not merely unsupported)."""


# name -> (number of angles, number of qubits)
GATES = {
    'id': (0, 1), 'x': (0, 1), 'y': (0, 1), 'z': (0, 1), 'h': (0, 1), 's': (0, 1), 'sdg': (0, 1), 't': (0, 1),
    'tdg': (0, 1), 'sx': (0, 1), 'sxdg': (0, 1),
    'p': (1, 1), 'u1': (1, 1), 'rx': (1, 1), 'ry': (1, 1), 'rz': (1, 1), 'u2': (2, 1), 'r': (2, 1),
    'u': (3, 1), 'u3': (3, 1),
    'cx': (0, 2), 'cy': (0, 2), 'cz': (0, 2), 'ch': (0, 2), 'swap': (0, 2), 'cs': (0, 2), 'csdg': (0, 2),
    'csx': (0, 2), 'dcx': (0, 2), 'iswap': (0, 2),
    'cp': (1, 2), 'cu1': (1, 2), 'crx': (1, 2), 'cry': (1, 2), 'crz': (1, 2), 'rxx': (1, 2), 'ryy': (1, 2),
    'rzz': (1, 2), 'cu3': (3, 2), 'cu': (4, 2),
    'ccx': (0, 3), 'ccz': (0, 3), 'cswap': (0, 3),
}
ALIASES = {'cnot': 'cx', 'CX': 'cx', 'U': 'u', 'phase': 'p', 'cphase': 'cp', 'toffoli': 'ccx', 'fredkin': 'cswap',
           'i': 'id'}
_SELF_INVERSE = {'id', 'x', 'y', 'z', 'h', 'cx', 'cy', 'cz', 'ch', 'swap', 'ccx', 'ccz', 'cswap'}
_INV_NAME = {'s': 'sdg', 'sdg': 's', 't': 'tdg', 'tdg': 't', 'sx': 'sxdg', 'sxdg': 'sx', 'cs': 'csdg', 'csdg': 'cs'}
_NEG_ALL = {'p', 'u1', 'rx', 'ry', 'rz', 'cp', 'cu1', 'crx', 'cry', 'crz', 'rxx', 'ryy', 'rzz'}

# gates NOT in Qiskit's qelib1.inc / the standard stdgates.inc get a definition in the written file; the reader
# recognises a definition with exactly this text (after whitespace normalisation) as the builtin gate of that name.
_DEFS = {
    'sxdg': 'gate sxdg a { h a; sdg a; h a; }',
    'r': 'gate r(theta, phi) a { u3(theta, phi - pi/2, pi/2 - phi) a; }',
    'rzz': 'gate rzz(theta) a, b { cx a, b; rz(theta) b; cx a, b; }',
    'rxx': 'gate rxx(theta) a, b { h a; h b; cx a, b; rz(theta) b; cx a, b; h a; h b; }',
    'ryy': 'gate ryy(theta) a, b { rx(pi/2) a; rx(pi/2) b; cx a, b; rz(theta) b; cx a, b; rx(-pi/2) a; rx(-pi/2) b; }',
    'ccz': 'gate ccz a, b, c { h c; ccx a, b, c; h c; }',
    'cu1': 'gate cu1(lambda) a, b { cp(lambda) a, b; }',
    'cs': 'gate cs a, b { cp(pi/2) a, b; }',
    'csdg': 'gate csdg a, b { cp(-pi/2) a, b; }',
    'csx': 'gate csx a, b { h b; cp(pi/2) a, b; h b; }',
    'dcx': 'gate dcx a, b { cx a, b; cx b, a; }',
    'iswap': 'gate iswap a, b { s a; s b; h a; cx a, b; cx b, a; h b; }',
    'cu3': ('gate cu3(theta, phi, lambda) a, b { p((lambda + phi)/2) a; p((lambda - phi)/2) b; cx a, b; '
            'u3(-theta/2, 0, -(phi + lambda)/2) b; cx a, b; u3(theta/2, phi, 0) b; }'),
}
# Dialects: 2 = Qiskit's extended qelib1.inc (qiskit.qasm2.LEGACY_INCLUDE_PATH, the one Qiskit / TKET / Cirq write);
# 3 = the stdgates.inc imported by qiskit_qasm3_import.  A gate missing there gets the definition above.
_NEED_DEF = {2: {'r', 'ryy', 'ccz', 'cs', 'csdg', 'dcx', 'iswap'},
             3: {'sxdg', 'r', 'rzz', 'rxx', 'ryy', 'ccz', 'cs', 'csdg', 'csx', 'dcx', 'iswap', 'cu1', 'cu3'}}
_DEF_ORDER = ['sxdg', 'r', 'rzz', 'rxx', 'ryy', 'ccz', 'cu1', 'cs', 'csdg', 'csx', 'dcx', 'iswap', 'cu3']


def _norm_ws(s):
    s = re.sub(r'\s+', ' ', s.strip())
    return re.sub(r'\s*([,;{}()])\s*', r'\1', s)


_DEF_NORM = {_norm_ws(v): k for k, v in _DEFS.items()}

_REFUSE = {'reset', 'if', 'else', 'while', 'for', 'def', 'opaque', 'box', 'delay', 'switch', 'return', 'break',
           'continue', 'extern', 'defcal', 'defcalgrammar', 'cal', 'output', 'duration', 'stretch', 'array',
           'complex', 'bool', 'let', 'end', 'pragma', 'barrier_'}
_FUNCS_NUM = {'sin': math.sin, 'cos': math.cos, 'tan': math.tan, 'exp': math.exp, 'ln': math.log,
              'sqrt': math.sqrt, 'arcsin': math.asin, 'arccos': math.acos, 'arctan': math.atan}
_NAME = r'[^\W\d]\w*'


# ============================================================================================ expression values
# A value is an `Ang` (linear) or a sympy expression (after a non-linear operation).
def _is_num(v):
    return isinstance(v, Ang) and set(v.c) <= {'rad'}


def _numval(v):
    return v.c.get('rad', Fraction(0))


def _to_sym(v):
    import sympy
    if not isinstance(v, Ang):
        return v
    e = sympy.Integer(0)
    for k, c in v.c.items():
        r = sympy.Rational(c.numerator, c.denominator)
        if k == 'pi':
            e += r * sympy.pi
        elif k == 'rad':
            e += r
        elif k.startswith('p:'):
            e += r * sympy.Symbol(k[2:])
        else:
            e += r * sympy.sympify(k[2:])
    return e


def _add(a, b, sign):
    if isinstance(a, Ang) and isinstance(b, Ang):
        return a + b if sign > 0 else a - b
    return _to_sym(a) + sign * _to_sym(b)


def _mul(a, b):
    if isinstance(a, Ang) and isinstance(b, Ang):
        if _is_num(a):
            return b.scale(_numval(a))
        if _is_num(b):
            return a.scale(_numval(b))
    return _to_sym(a) * _to_sym(b)


def _div(a, b):
    if isinstance(a, Ang) and isinstance(b, Ang) and _is_num(b):
        d = _numval(b)
        if d == 0:
            raise QasmError('division by zero in an angle expression')
        return a.scale(1 / d)
    return _to_sym(a) / _to_sym(b)


def _pow(a, b, rec):
    if _is_num(a) and _is_num(b):
        x, e = _numval(a), _numval(b)
        if e.denominator == 1:
            if abs(e) > 4096:
                raise Unsupported('exponent too large in an angle expression')
            if x == 0 and e < 0:
                raise QasmError('0 ** negative in an angle expression')
            return Ang({'rad': x ** int(e)})
        try:
            y = float(x) ** float(e)
        except (ValueError, OverflowError, ZeroDivisionError):
            raise QasmError('cannot evaluate a power in an angle expression')
        if isinstance(y, complex) or y != y or abs(y) == float('inf'):
            raise QasmError('cannot evaluate a power in an angle expression')
        rec['n_func'] = rec.get('n_func', 0) + 1
        return Ang({'rad': Fraction(y)})
    if _is_num(b) and _numval(b).denominator == 1 and abs(_numval(b)) <= 64:
        return _to_sym(a) ** int(_numval(b))
    raise Unsupported('unsupported power in an angle expression')


def _func(name, a, rec):
    if name not in _FUNCS_NUM:
        raise Unsupported('unsupported function %s in an angle expression' % name)
    if _is_num(a):
        try:
            y = _FUNCS_NUM[name](float(_numval(a)))
        except (ValueError, OverflowError):
            raise QasmError('cannot evaluate %s(...) in an angle expression' % name)
        rec['n_func'] = rec.get('n_func', 0) + 1
        return Ang({'rad': Fraction(y)})
    import sympy
    f = {'sin': sympy.sin, 'cos': sympy.cos, 'tan': sympy.tan, 'exp': sympy.exp, 'ln': sympy.log,
         'sqrt': sympy.sqrt, 'arcsin': sympy.asin, 'arccos': sympy.acos, 'arctan': sympy.atan}[name]
    return f(_to_sym(a))


_TOK = re.compile(r'\s*(?:(\d+\.\d*(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)|(\d+)'
                  r'|(' + _NAME + r')|(\*\*|[-+*/^(),]))')
# Integers are exactly representable as floats up to 2**53; an integer that is larger changes its value when it is
# converted to float (as every standard reader does when it meets an angle), so it is refused.
INT_LIMIT = 1 << 53


def _check_int(n, s):
    if abs(n) > INT_LIMIT:
        raise Unsupported('integer %d in angle expression %r is larger than 2**53: it is not exactly a float, '
                          'readers would round it' % (n, s))
    return n


def _tokens(s, version=2):
    pos, out = 0, []
    s = s.strip()
    while pos < len(s):
        m = _TOK.match(s, pos)
        if not m or m.end() == pos:
            raise QasmError('cannot read angle expression %r' % s)
        pos = m.end()
        fl, it, name, op = m.groups()
        if fl is not None:
            out.append(('num', Fraction(float(fl))))
        elif it is not None:
            out.append(('int', Fraction(_check_int(int(it), s))))
        elif name is not None:
            out.append(('name', name))
        elif op == '^':
            if version == 3:
                raise Unsupported('^ is bitwise XOR in OpenQASM 3 (not a power): %r' % s)
            out.append(('op', '**'))
        else:
            out.append(('op', op))
    return out


class IntConst:
    """Marker returned by a lookup for a name of integer type (OpenQASM 3 `const int n = ...`)."""

    def __init__(self, value):
        self.value = value


def eval_expr(s, lookup, rec, version=2):
    """Angle expression text -> value (Ang or sympy).  lookup(name) -> value, IntConst or None.

    Types follow the standard.  OpenQASM 2: every number is real.  OpenQASM 3: integer literals (and `const int`) are
    integers, `pi`, float literals, parameters and functions are floats; + - * ** of two integers is an integer, `/` of
    two integers is INTEGER division (OpenQASM 3 spec, classical types: "integer division `/`", example 3 / 2 = 1).
    The spec does not fix the rounding of a non-exact quotient (Qiskit rounds down, C truncates), so a non-exact
    integer quotient is refused (Unsupported) instead of guessed; an exact one (6/2) is the integer.  A negative
    integer power is refused the same way.  Integers above 2**53 are refused (see INT_LIMIT)."""
    toks = _tokens(s, version)
    pos = [0]
    typed = version == 3

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else (None, None)

    def eat():
        t = toks[pos[0]]
        pos[0] += 1
        return t

    def both_int(x, y):
        return typed and x[1] and y[1]

    def int_result(v):
        _check_int(_numval(v), s)
        return v, True

    def expr():
        v = term()
        while peek() in (('op', '+'), ('op', '-')):
            _, o = eat()
            w = term()
            r = _add(v[0], w[0], 1 if o == '+' else -1)
            v = int_result(r) if both_int(v, w) else (r, False)
        return v

    def term():
        v = unary()
        while peek() in (('op', '*'), ('op', '/')):
            _, o = eat()
            w = unary()
            if o == '*':
                r = _mul(v[0], w[0])
                v = int_result(r) if both_int(v, w) else (r, False)
            elif both_int(v, w):
                x, y = _numval(v[0]), _numval(w[0])
                if y == 0:
                    raise QasmError('division by zero in an angle expression')
                if x % y:
                    raise Unsupported('integer division %s/%s in angle expression %r: in OpenQASM 3 `/` of two '
                                      'integers is integer division, so this is not %s; write %s.0/%s for a real '
                                      'quotient' % (x, y, s, x / y, x, y))
                v = int_result(Ang({'rad': x / y}))
            else:
                v = (_div(v[0], w[0]), False)
        return v

    def unary():
        if peek() == ('op', '-'):
            eat()
            v = unary()
            return _add(Ang(), v[0], -1), v[1]
        if peek() == ('op', '+'):
            eat()
            return unary()
        return power()

    def power():
        v = atom()
        if peek() == ('op', '**'):
            eat()
            w = unary()
            if both_int(v, w):
                if _numval(w[0]) < 0:
                    raise Unsupported('negative integer power in angle expression %r (integer type in OpenQASM 3)'
                                      % s)
                if _numval(w[0]) > 4096:
                    raise Unsupported('exponent too large in an angle expression')
                return int_result(Ang({'rad': _numval(v[0]) ** int(_numval(w[0]))}))
            return _pow(v[0], w[0], rec), False
        return v

    def atom():
        kind, val = peek()
        if kind is None:
            raise QasmError('truncated angle expression %r' % s)
        eat()
        if kind == 'num':
            return Ang({'rad': val}), False
        if kind == 'int':
            return Ang({'rad': val}), True
        if kind == 'name':
            if peek() == ('op', '('):
                eat()
                a = expr()
                if peek() != ('op', ')'):
                    raise QasmError('missing ) in %r' % s)
                eat()
                return _func(val, a[0], rec), False
            if val in ('pi', 'π'):
                return Ang.pi(1), False
            if val in ('tau', 'τ'):
                return Ang.pi(2), False
            v = lookup(val)
            if v is None:
                raise QasmError('unknown name %r in angle expression %r' % (val, s))
            if isinstance(v, IntConst):
                return v.value, True
            return v, False
        if val == '(':
            v = expr()
            if peek() != ('op', ')'):
                raise QasmError('missing ) in %r' % s)
            eat()
            return v
        raise QasmError('unexpected %r in angle expression %r' % (val, s))
    v = expr()
    if pos[0] != len(toks):
        raise QasmError('trailing tokens in angle expression %r' % s)
    return v[0]


def _snap_rad(a, snap, rec):
    """Read the radian constant of `a` as pi*p/2^k when it is within 32 ulp of such a value (recorded)."""
    r = a.c.get('rad')
    if not snap or not r:
        if r:
            rec['n_rad'] = rec.get('n_rad', 0) + 1
        return a
    x = float(r)
    if x != x or abs(x) == float('inf'):
        raise QasmError('angle constant out of range')
    tmp = {}
    b = from_float(x, True, tmp)
    if 'pi' in b.c:
        d = dict(a.c)
        del d['rad']
        out = Ang(d) + b
        rec['n_float'] = rec.get('n_float', 0) + 1
        rec['max_abs_dev'] = max(rec.get('max_abs_dev', 0.0), tmp.get('max_abs_dev', 0.0))
        sn = rec.setdefault('snapped', [])
        if len(sn) < 50:
            sn.append((x, str(b.c['pi']) + '*pi'))
        return out
    rec['n_rad'] = rec.get('n_rad', 0) + 1
    return a


def to_ang(v, snap, rec):
    if isinstance(v, Ang):
        return _snap_rad(v, snap, rec)
    import sympy
    a = from_sympy(sympy.expand(v), False, None)
    if any(k.startswith('o:') for k in a.c):
        rec['n_opaque'] = rec.get('n_opaque', 0) + 1
    return _snap_rad(a, snap, rec)


# ============================================================================================ the circuit
class Circ:
    """Gate-level circuit with exact angles.  gates: list of (name, qubits tuple, angles tuple of Ang)."""

    def __init__(self, n, gates=None, gphase=None, params=None, measures=None, ncl=0, rec=None):
        self.n = n
        self.gates = list(gates or [])
        self.gphase = gphase if gphase is not None else Ang()
        self.params = dict(params or {})        # parameter name -> declared type text ('float[64]', 'angle[32]')
        self.measures = list(measures or [])    # terminal measurements (qubit, classical bit), in order
        self.ncl = ncl
        self.rec = dict(rec or {})

    def key(self):
        """Exact content (for equality tests): n, gates, global phase, parameter names, measurements."""
        return (self.n, tuple(self.gates), self.gphase, tuple(sorted(self.params)), tuple(self.measures))

    def prims(self):
        prims = []
        for name, qs, angs in self.gates:
            prims += _expand(name, tuple(qs), list(angs))
        if self.gphase.c:
            prims.append(('gph', self.gphase))
        return self.n, prims

    def param_atoms(self):
        s = set()
        for _, _, angs in self.gates:
            for a in angs:
                s |= {k for k in a.c if k.startswith(('p:', 'o:'))}
        return s | {k for k in self.gphase.c if k.startswith(('p:', 'o:'))}


# ============================================================================================ reading
def _inverse_gate(g):
    name, qs, angs = g
    if name == 'gphase':
        return ('gphase', qs, (-angs[0],))
    if name in _SELF_INVERSE:
        return g
    if name in _INV_NAME:
        return (_INV_NAME[name], qs, angs)
    if name in _NEG_ALL:
        return (name, qs, tuple(-a for a in angs))
    if name in ('u', 'u3'):
        t, f, l = angs
        return (name, qs, (-t, -l, -f))
    raise Unsupported('inv @ is not supported for gate %s' % name)


def _ctrl1(g, c):
    """Single-control version of gate g (control qubit c) as one gate of the table."""
    name, qs, angs = g
    if name == 'gphase':
        return ('p', (c,), angs)
    table = {'x': 'cx', 'y': 'cy', 'z': 'cz', 'h': 'ch', 'swap': 'cswap', 'p': 'cp', 'u1': 'cu1', 'rx': 'crx',
             'ry': 'cry', 'rz': 'crz', 's': 'cs', 'sdg': 'csdg', 'sx': 'csx', 'cx': 'ccx', 'cz': 'ccz'}
    if name in table:
        return (table[name], (c,) + tuple(qs), angs)
    if name in ('u', 'u3', 'u2'):
        # OpenQASM 3 stdgates.inc: U(t,f,l) = e^{it/2} * (Qiskit U), u3/u2 = e^{-i(f+l)/2} * (Qiskit U3/U2).  Under
        # ctrl @ these global phases become relative phases, and Qiskit's importer reads them without the phase, so
        # the standard and the most common reader disagree: refused (FIX1 / AUD1 V1).
        raise Unsupported('ctrl @ / negctrl @ over %s: the OpenQASM 3 standard (stdgates.inc phase of U / u3 / u2) and '
                          'Qiskit read it differently; write cu(theta, phi, lambda, gamma) or cp / crz instead' % name)
    raise Unsupported('ctrl @ is not supported for gate %s' % name)


class _Reader:
    def __init__(self, snap, terminal_measure):
        self.snap = snap
        self.tm = terminal_measure
        self.version = None
        self.qregs, self.cregs = {}, {}
        self.n = 0
        self.ncl = 0
        self.defs = {}
        self.params = {}
        self.consts = {}
        self.gates = []
        self.gphase = Ang()
        self.meas = []          # (position in gates, qubit, classical bit)
        self.rec = {}
        self.pragma_params = {}

    # ---------------------------------------------------------------- text level
    @staticmethod
    def strip(text):
        pragmas = re.findall(r'//\s*qoptct-param:\s*(' + _NAME + r')(?:\s+([A-Za-z0-9_\[\]]+))?', text)
        text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
        text = re.sub(r'//[^\n]*', '', text)
        return text, pragmas

    @staticmethod
    def statements(s):
        i, n = 0, len(s)
        while i < n:
            while i < n and s[i] in ' \t\r\n;':
                i += 1
            if i >= n:
                break
            depth, j = 0, i
            while j < n:
                ch = s[j]
                if ch == '{':
                    depth += 1
                elif ch == '}':
                    depth -= 1
                    if depth == 0:
                        j += 1
                        break
                elif ch == ';' and depth == 0:
                    break
                j += 1
            if depth > 0:
                raise QasmError('unbalanced { } near: %s' % s[i:i + 60])
            yield s[i:j].strip()
            i = j + 1 if j < n and s[j] == ';' else j

    # ---------------------------------------------------------------- values
    def lookup_factory(self, env):
        def lookup(name):
            if env is not None and name in env:
                return env[name]
            if name in self.consts:
                return self.consts[name]
            if name in self.params:
                return Ang({'p:' + name: 1})
            return None
        return lookup

    def value(self, text, env=None):
        return eval_expr(text, self.lookup_factory(env), self.rec, self.version or 2)

    def ang(self, v):
        return to_ang(v, self.snap, self.rec)

    # ---------------------------------------------------------------- statements
    def read(self, text):
        text, pragmas = self.strip(text)
        for nm, ty in pragmas:
            self.pragma_params[nm] = ty or 'float[64]'
        stmts = list(self.statements(text))
        if not stmts or not re.match(r'OPENQASM\s+(\d+(?:\.\d+)?)$', stmts[0]):
            raise QasmError('missing OPENQASM header')
        v = re.match(r'OPENQASM\s+(\d+(?:\.\d+)?)$', stmts[0]).group(1)
        if v.split('.')[0] == '2':
            self.version = 2
        elif v.split('.')[0] == '3':
            self.version = 3
        else:
            raise Unsupported('OpenQASM version %s is not supported' % v)
        for nm, ty in self.pragma_params.items():
            self.params[nm] = ty
        for st in stmts[1:]:
            self.statement(st)
        self.check_terminal()

    def statement(self, st):
        m = re.match(r'(' + _NAME + r')', st)
        word = m.group(1) if m else ''
        if word in _REFUSE:
            raise Unsupported('unsupported statement (%s): %s' % (word, st[:80]))
        if word == 'OPENQASM':
            raise QasmError('second OPENQASM header')
        if word == 'include':
            f = re.match(r'include\s*"([^"]*)"$', st)
            if not f or f.group(1) not in ('qelib1.inc', 'stdgates.inc'):
                raise Unsupported('include other than qelib1.inc / stdgates.inc: %s' % st[:80])
            return
        if word == 'barrier':
            self.rec['n_barrier'] = self.rec.get('n_barrier', 0) + 1
            return
        if word in ('qreg', 'qubit', 'creg', 'bit'):
            return self.declare(word, st)
        if word == 'input':
            return self.declare_input(st)
        if word in ('const', 'float', 'int', 'uint', 'angle'):
            return self.declare_const(st)
        if word == 'gate':
            return self.define(st)
        if word == 'measure' or re.match(r'.*=\s*measure\b', st, re.S):
            return self.measure(st)
        if re.match(_NAME + r'(\s*\[[^\]]*\])?\s*[-+*/]?=', st):
            raise Unsupported('assignment is not supported: %s' % st[:80])
        self.call(st, None, None, 0, self.gates, [])
        return None

    def declare(self, word, st):
        m = (re.match(r'(qreg|creg)\s+(' + _NAME + r')\s*\[\s*(\d+)\s*\]$', st) or
             re.match(r'(qubit|bit)\s*\[\s*(\d+)\s*\]\s*(' + _NAME + r')$', st) or
             re.match(r'(qubit|bit)\s+(' + _NAME + r')$', st))
        if not m:
            raise QasmError('cannot read declaration: %s' % st[:80])
        g = m.groups()
        if g[0] in ('qreg', 'creg'):
            nm, sz = g[1], int(g[2])
        elif len(g) == 3 and g[1].isdigit():
            nm, sz = g[2], int(g[1])
        else:
            nm, sz = g[1], 1
        quantum = word in ('qreg', 'qubit')
        regs = self.qregs if quantum else self.cregs
        if nm in self.qregs or nm in self.cregs:
            raise QasmError('register %s declared twice' % nm)
        if quantum:
            regs[nm] = (self.n, sz)
            self.n += sz
        else:
            regs[nm] = (self.ncl, sz)
            self.ncl += sz

    def declare_input(self, st):
        m = re.match(r'input\s+(float|angle)\s*(?:\[\s*(\d+)\s*\])?\s+(' + _NAME + r')$', st)
        if not m:
            raise Unsupported('unsupported input declaration (only float / angle scalars): %s' % st[:80])
        ty = m.group(1) + ('[%s]' % m.group(2) if m.group(2) else '')
        nm = m.group(3)
        if nm in self.params or nm in self.consts:
            raise QasmError('name %s declared twice' % nm)
        self.params[nm] = ty

    def declare_const(self, st):
        m = re.match(r'(?:const\s+)?(float|int|uint)\s*(?:\[\s*(\d+)\s*\])?\s+(' + _NAME + r')\s*=\s*(.+)$', st, re.S)
        if not m:
            raise Unsupported('unsupported declaration (angle[n] values are fixed-point and not read; '
                              'only float / int with an initialiser): %s' % st[:80])
        ty, width, nm, init = m.groups()
        if ty == 'float' and width is not None and int(width) != 64:
            raise Unsupported('float[%s] is not double precision (its value would be rounded): %s' % (width, st[:80]))
        if ty != 'float' and not re.match(r'[-+]?\d+$', init.strip()):
            raise Unsupported('int declaration with a non-literal initialiser: %s' % st[:80])
        if nm in self.params or nm in self.consts:
            raise QasmError('name %s declared twice' % nm)
        v = self.value(init)
        if ty == 'float':
            self.consts[nm] = v
            return
        k = int(_numval(v))
        if width is not None:
            w = int(width)
            lo, hi = (-(1 << (w - 1)), (1 << (w - 1)) - 1) if ty == 'int' else (0, (1 << w) - 1)
            if not lo <= k <= hi:
                raise Unsupported('%s[%d] cannot hold %d: %s' % (ty, w, k, st[:80]))
        elif ty == 'uint' and k < 0:
            raise Unsupported('uint cannot hold %d: %s' % (k, st[:80]))
        self.consts[nm] = IntConst(v) if self.version == 3 else v

    def define(self, st):
        g = re.match(r'gate\s+(' + _NAME + r')\s*(?:\(([^)]*)\))?\s*([^{]*)\{(.*)\}$', st, re.S)
        if not g:
            raise QasmError('cannot read gate definition: %s' % st[:80])
        name = g.group(1)
        if _norm_ws(st) in _DEF_NORM and _DEF_NORM[_norm_ws(st)] == name:
            return                                  # our own canonical definition of a builtin
        fpar = [a.strip() for a in (g.group(2) or '').split(',') if a.strip()]
        fq = [a.strip() for a in g.group(3).split(',') if a.strip()]
        body = [b for b in self.statements(g.group(4)) if b]
        self.defs[name] = (fpar, fq, body)

    def qubits_of(self, a, qmap):
        a = a.strip()
        if qmap is not None:
            if a not in qmap:
                raise QasmError('unknown qubit argument %s in a gate body' % a)
            return [qmap[a]]
        m = re.match(r'(' + _NAME + r')\s*\[\s*(\d+)\s*\]$', a)
        if m:
            if m.group(1) not in self.qregs:
                raise QasmError('unknown register in %s' % a)
            base, sz = self.qregs[m.group(1)]
            k = int(m.group(2))
            if k >= sz:
                raise QasmError('index out of range: %s' % a)
            return [base + k]
        if a in self.qregs:
            base, sz = self.qregs[a]
            return list(range(base, base + sz))
        raise QasmError('unknown qubit argument: %s' % a)

    def measure(self, st):
        m = (re.match(r'measure\s+(.+?)\s*->\s*(.+)$', st, re.S) or re.match(r'(.+?)\s*=\s*measure\s+(.+)$', st, re.S)
             or re.match(r'measure\s+(.+)$', st, re.S))
        if not m:
            raise QasmError('cannot read measurement: %s' % st[:80])
        g = m.groups()
        if st.startswith('measure'):
            qa, ca = g[0], (g[1] if len(g) > 1 else None)
        else:
            ca, qa = g
        qs = self.qubits_of(qa, None)
        cs = None
        if ca is not None:
            ca = ca.strip()
            mm = re.match(r'(' + _NAME + r')\s*\[\s*(\d+)\s*\]$', ca)
            if mm and mm.group(1) in self.cregs:
                cs = [self.cregs[mm.group(1)][0] + int(mm.group(2))]
            elif ca in self.cregs:
                b, sz = self.cregs[ca]
                cs = list(range(b, b + sz))
            else:
                raise QasmError('unknown classical bit: %s' % ca)
            if len(cs) != len(qs):
                raise QasmError('measurement register size mismatch: %s' % st[:80])
        if self.tm == 'error':
            raise Unsupported('measurement (pass terminal_measure="keep" to accept final measurements): %s' % st[:80])
        for i, q in enumerate(qs):
            self.meas.append((len(self.gates), q, cs[i] if cs else None))

    def check_terminal(self):
        last = {}
        for pos, g in enumerate(self.gates):
            for q in g[1]:
                last[q] = pos
        seen = set()
        for pos, q, c in self.meas:
            if q in last and last[q] >= pos:
                raise Unsupported('mid-circuit measurement of qubit %d (only final measurements are supported)' % q)
            if q in seen:
                raise Unsupported('qubit %d is measured twice' % q)
            seen.add(q)

    # ---------------------------------------------------------------- gate calls
    @staticmethod
    def split_top(s):
        out, depth, cur = [], 0, ''
        for ch in s:
            if ch == ',' and depth == 0:
                out.append(cur.strip())
                cur = ''
                continue
            depth += ch in '(['
            depth -= ch in ')]'
            cur += ch
        if cur.strip():
            out.append(cur.strip())
        return out

    def call(self, st, env, qmap, depth, out, stack):
        if depth > 64:
            raise QasmError('gate definitions nested too deep')
        st = st.strip()
        if not st:
            return
        i, mods = 0, []
        while True:
            m = re.match(r'\s*(ctrl|negctrl|inv|pow)\b', st[i:])
            if not m:
                break
            kind = m.group(1)
            i += m.end()
            arg = None
            mm = re.match(r'\s*\(', st[i:])
            if mm:
                j, d = i + mm.end(), 1
                while j < len(st) and d:
                    d += (st[j] == '(') - (st[j] == ')')
                    j += 1
                if d:
                    raise QasmError('unbalanced ( in %s' % st[:80])
                arg = st[i + mm.end():j - 1]
                i = j
            m2 = re.match(r'\s*@', st[i:])
            if not m2:
                raise QasmError('cannot read modifier in: %s' % st[:80])
            i += m2.end()
            mods.append((kind, arg))
        m = re.match(r'\s*(' + _NAME + r')', st[i:])
        if not m:
            raise QasmError('cannot read statement: %s' % st[:80])
        name = m.group(1)
        i += m.end()
        ptexts = []
        mm = re.match(r'\s*\(', st[i:])
        if mm:
            j, d = i + mm.end(), 1
            while j < len(st) and d:
                d += (st[j] == '(') - (st[j] == ')')
                j += 1
            if d:
                raise QasmError('unbalanced ( in %s' % st[:80])
            ptexts = self.split_top(st[i + mm.end():j - 1])
            i = j
        qargs = [self.qubits_of(a, qmap) for a in self.split_top(st[i:])]
        vals = [self.value(p, env) for p in ptexts]
        # broadcast
        sizes = {len(a) for a in qargs if len(a) > 1}
        if len(sizes) > 1:
            raise QasmError('register sizes differ in: %s' % st[:80])
        reps = sizes.pop() if sizes else 1
        for r in range(reps):
            qs = [a[r] if len(a) > 1 else a[0] for a in qargs]
            if len(set(qs)) != len(qs):
                raise QasmError('repeated qubit in: %s' % st[:80])
            gl = self.apply(mods, name, vals, qs, env, depth, stack)
            out.extend(gl)

    def apply(self, mods, name, vals, qs, env, depth, stack):
        if mods:
            kind, arg = mods[0]
            rest = mods[1:]
            if kind == 'pow':
                raise Unsupported('pow @ modifier is not supported')
            if kind == 'inv':
                return [_inverse_gate(g) for g in reversed(self.apply(rest, name, vals, qs, env, depth, stack))]
            k = 1
            if arg is not None:
                if not re.match(r'\s*\d+\s*$', arg):
                    raise Unsupported('ctrl count must be an integer literal: %s' % arg)
                k = int(arg)
            if k < 1 or k > len(qs):
                raise QasmError('bad number of controls in a modifier')
            ctrls, tq = qs[:k], qs[k:]
            gl = self.apply(rest, name, vals, tq, env, depth, stack)
            if kind == 'negctrl':
                pre = [('x', (c,), ()) for c in ctrls]
            else:
                pre = []
            res = []
            for g in gl:
                for c in reversed(ctrls):
                    g = _ctrl1(g, c)
                res.append(g)
            return pre + res + pre
        # no modifier
        if name in self.defs and name not in stack:
            fpar, fq, body = self.defs[name]
            if len(fpar) != len(vals) or len(fq) != len(qs):
                raise QasmError('wrong arity in a call of %s' % name)
            env2 = dict(zip(fpar, vals))
            qmap2 = dict(zip(fq, qs))
            out = []
            for b in body:
                self.call(b, env2, qmap2, depth + 1, out, stack + [name])
            return out
        name = ALIASES.get(name, name)
        if name == 'gphase':
            if len(vals) != 1 or qs:
                raise QasmError('gphase takes one angle and no qubits')
            return [('gphase', (), (self.ang(vals[0]),))]
        if name not in GATES:
            raise Unsupported('unsupported gate: %s' % name)
        if self.version == 3 and name in ('u', 'u3', 'u2'):
            # global phase of U / u3 / u2 differs between stdgates.inc and Qiskit (see _ctrl1): counted, and the
            # report of rot fold then never claims equality including the global phase
            self.rec['n_phase_convention'] = self.rec.get('n_phase_convention', 0) + 1
        npar, nq = GATES[name]
        if len(vals) != npar or len(qs) != nq:
            raise QasmError('gate %s takes %d angle(s) and %d qubit(s)' % (name, npar, nq))
        return [(name, tuple(qs), tuple(self.ang(v) for v in vals))]


def loads(text, snap=True, terminal_measure='error'):
    """OpenQASM 2 / 3 text (or the path of a file) -> Circ.  terminal_measure: 'error' (default; any measurement is
    Unsupported) or 'keep' (final measurements are kept in Circ.measures and written back)."""
    if terminal_measure not in ('error', 'keep'):
        raise ValueError('terminal_measure must be "error" or "keep"')
    r = _Reader(snap, terminal_measure)
    r.read(text)
    gates, gph = [], r.gphase
    for g in r.gates:
        if g[0] == 'gphase':
            gph = gph + g[2][0]
        else:
            gates.append(g)
    if r.meas:
        # positions shift when gphase entries are removed; measurements are terminal, so only their order matters
        r.rec['n_final_measure'] = len(r.meas)
    c = Circ(r.n, gates, gph, r.params, [(q, c if c is not None else i) for i, (_, q, c) in enumerate(r.meas)],
             max(r.ncl, len(r.meas)), r.rec)
    c.rec['qasm_version'] = r.version
    return c


def read_qasm(path, snap=True, terminal_measure='error'):
    with open(path, encoding='utf-8') as f:
        return loads(f.read(), snap, terminal_measure)


# ============================================================================================ writing
_RESERVED = {'pi', 'tau', 'euler', 'input', 'output', 'gate', 'qubit', 'bit', 'qreg', 'creg', 'float', 'int', 'uint',
             'angle', 'const', 'measure', 'reset', 'barrier', 'if', 'else', 'for', 'while', 'let', 'def', 'include',
             'OPENQASM', 'U', 'CX', 'lambda', 'true', 'false', 'q', 'c', 'gphase', 'ctrl', 'negctrl', 'inv', 'pow',
             'sin', 'cos', 'tan', 'exp', 'ln', 'sqrt', 'arcsin', 'arccos', 'arctan'} | set(GATES) | set(ALIASES)


def _safe_names(names, version):
    out, used = {}, set()
    for nm in sorted(names):
        s = re.sub(r'[^A-Za-z0-9_]' if version == 2 else r'[^\w]', '_', nm)
        if not s or s[0].isdigit() or (version == 2 and not s[0].islower()) or s in _RESERVED:
            s = 'p_' + s
        base, k = s, 1
        while s in used:
            k += 1
            s = '%s_%d' % (base, k)
        used.add(s)
        out[nm] = s
    return out


def _fmt_float(x):
    s = repr(float(x))
    if 'e' in s:
        mant, ex = s.split('e')
        if '.' not in mant:
            mant += '.0'
        return mant + 'e' + ex
    return s if '.' in s else s + '.0'


def _float_terms(x, max_terms=4):
    """Exact Fraction x -> list of at most max_terms floats whose EXACT sum is x (greedy: nearest float, then the
    rest), or None when x is not such a sum (e.g. 1/3, or too many bits)."""
    out, r = [], Fraction(x)
    while r and len(out) < max_terms:
        f = float(r)
        if f == 0.0 or f != f or abs(f) == float('inf'):
            return None
        out.append(f)
        r -= Fraction(f)
    return out if not r else None


def _sum_text(fl, suffix):
    """Floats -> '(a + b - c)' with suffix after each term ('*pi'); one term without parentheses."""
    s = ''
    for i, f in enumerate(fl):
        t = _fmt_float(abs(f)) + suffix
        s = (('-' if f < 0 else '') + t) if i == 0 else s + (' - ' if f < 0 else ' + ') + t
    return s if len(fl) == 1 else '(' + s + ')'


def _opaque_text(atom, names, version=2):
    import sympy
    e = sympy.sympify(atom[2:])
    e = e.subs({sympy.Symbol(k): sympy.Symbol(v) for k, v in names.items()}, simultaneous=True)
    # OpenQASM 2 writes a power as ^; in OpenQASM 3 ^ is XOR, so ** is kept there
    s = str(e).replace('**', '^') if version == 2 else str(e)
    return s


def ang_to_str(A, names=None, exact=False, wrec=None, version=2):
    """Exact angle -> expression text.  names: parameter name -> written name.  See the module docstring."""
    names = names or {}
    terms = []

    def coef_text(c, base):
        num, den = c.numerator, c.denominator
        mag = abs(num)
        if max(mag, den) > (1 << 20):
            # FIX2: literals above 2**20 are refused by the standard-reading gate (qoptct.stdgate); a coefficient that
            # is an exact sum of at most 4 floats (e.g. n/2^k) is written as `f*base` terms with small literals
            fl = _float_terms(abs(c))
            if fl is not None and all(abs(f) <= (1 << 20) for f in fl):
                return num < 0, _sum_text(fl, '*' + base)
        if max(mag, den) > INT_LIMIT:
            # integer literals above 2**53 are rounded by every standard reader: write the coefficient as an exact
            # sum of floats (float * base terms) or, if that is impossible, as the nearest float (inexact, recorded)
            fl = _float_terms(abs(c))
            if fl is None:
                fl = [float(abs(c))]
                if wrec is not None:
                    wrec['render_err'] = wrec.get('render_err', Fraction(0)) + abs(Fraction(fl[0]) - abs(c))
                    wrec['n_rendered'] = wrec.get('n_rendered', 0) + 1
            return num < 0, _sum_text(fl, '*' + base)
        if base == 'pi' and den != 1 and mag > 100000:
            # R4: `N*pi/D` has the intermediate value N*pi, which the standard-reading gate refuses above 2**20; the same
            # value as (pi/D)*N is evaluated left to right with a small intermediate (read exactly by our reader as well)
            return num < 0, 'pi/%d*%d' % (den, mag)
        t = base if mag == 1 else '%d*%s' % (mag, base)
        if den != 1:
            t += '/%d' % den
        return num < 0, t
    for k in sorted(A.c):
        if k.startswith('p:'):
            terms.append(coef_text(A.c[k], names.get(k[2:], k[2:])))
    for k in sorted(A.c):
        if k.startswith('o:'):
            terms.append(coef_text(A.c[k], '(' + _opaque_text(k, names, version) + ')'))
    if 'pi' in A.c:
        terms.append(coef_text(A.c['pi'], 'pi'))
    r = A.c.get('rad')
    if r:
        f = float(r)
        if Fraction(f) == r:
            terms.append((r < 0, _fmt_float(abs(f))))
        elif exact and (_float_terms(abs(r)) is not None or max(abs(r.numerator), r.denominator) <= INT_LIMIT):
            # Never `n/d` of integer literals: in OpenQASM 3 that is INTEGER division (FIX1 / AUD1 K1).  An exact
            # sum of floats (a dyadic value: sums and halves of float angles) or a quotient of two exact float
            # literals n.0/d.0 (n, d <= 2**53) means the exact value; a standard reader computes it in floating point
            # (rounding only, as for pi/3).
            fl = _float_terms(abs(r))
            if fl is not None:
                terms.append((r < 0, _sum_text(fl, '')))
            else:
                terms.append((r < 0, '%d.0/%d.0' % (abs(r.numerator), r.denominator)))
        else:
            terms.append((f < 0, _fmt_float(abs(f))))
            if wrec is not None:
                wrec['render_err'] = wrec.get('render_err', Fraction(0)) + abs(Fraction(f) - r)
                wrec['n_rendered'] = wrec.get('n_rendered', 0) + 1
    if not terms:
        return '0'
    s = ''
    for i, (neg, t) in enumerate(terms):
        if i == 0:
            s = ('-' if neg else '') + t
        else:
            s += (' - ' if neg else ' + ') + t
    return s


def dumps(circ, version=3, exact=False, wrec=None, allow_free_params=False):
    """Circ -> OpenQASM text (version 2 or 3).  wrec (dict) receives rendering facts: 'render_err' (exact Fraction:
    sum of |written - exact| over radian constants), 'n_rendered', 'global_phase_dropped', 'param_names'."""
    if version not in (2, 3):
        raise ValueError('version must be 2 or 3')
    wrec = wrec if wrec is not None else {}
    names = _safe_names(set(circ.params) | {k[2:] for k in circ.param_atoms() if k.startswith('p:')}, version)
    if version == 2 and names and not allow_free_params:
        raise Unsupported('OpenQASM 2 has no parameters: pass allow_free_params=True to write the non-standard '
                          '"// qoptct-param:" extension, or bind the parameters')
    wrec['param_names'] = {k: v for k, v in names.items() if k != v}
    used = {g[0] for g in circ.gates}
    L = ['OPENQASM %d.0;' % version, 'include "%s";' % ('qelib1.inc' if version == 2 else 'stdgates.inc')]
    for nm in _DEF_ORDER:
        if nm in used and nm in _NEED_DEF[version]:
            L.append(_DEFS[nm])
    for nm in sorted(names):
        ty = circ.params.get(nm, 'float[64]')
        if version == 3:
            L.append('input %s %s;' % (ty.replace('[', '[', 1), names[nm]))
        else:
            L.append('// qoptct-param: %s %s' % (names[nm], ty))
    if circ.n:
        L.append('qreg q[%d];' % circ.n if version == 2 else 'qubit[%d] q;' % circ.n)
    if circ.measures:
        L.append('creg c[%d];' % circ.ncl if version == 2 else 'bit[%d] c;' % circ.ncl)
    if circ.gphase.c:
        t = ang_to_str(circ.gphase, names, exact, wrec, version)
        if version == 3:
            L.append('gphase(%s);' % t)
        else:
            L.append('// global phase (not representable in OpenQASM 2): %s' % t)
            wrec['global_phase_dropped'] = repr(circ.gphase)
    for name, qs, angs in circ.gates:
        s = name
        if angs:
            s += '(' + ', '.join(ang_to_str(a, names, exact, wrec, version) for a in angs) + ')'
        if name == 'u' and version == 3:
            s = 'U' + s[1:]
        s += ' ' + ', '.join('q[%d]' % q for q in qs) + ';'
        L.append(s)
    for q, c in circ.measures:
        L.append(('measure q[%d] -> c[%d];' if version == 2 else 'c[%d] = measure q[%d];')
                 % ((q, c) if version == 2 else (c, q)))
    return '\n'.join(L) + '\n'


def prims_to_circ(n, prims, phase_gate='p', params=None, rec=None, measures=None, ncl=0, ladder='star'):
    """Primitive list (h x cx swap ph gph) -> Circ.  A phase on several wires is written as CX ladder, phase gate on
    the last wire, reversed ladder (the same as circuit.to_qiskit).  ladder='tree' (D1): the parities are collected in
    a balanced tree instead (same number of CX, depth ceil(log2 k) instead of k - 1); the proof reads the written text."""
    gates, gph = [], Ang()
    for p in prims:
        t = p[0]
        if t in ('h', 'x'):
            gates.append((t, (p[1],), ()))
        elif t in ('cx', 'swap'):
            gates.append((t, (p[1], p[2]), ()))
        elif t == 'gph':
            gph = gph + p[1]
        elif t == 'ph':
            qs, a = p[1], p[2]
            if ladder == 'tree' and len(qs) > 2:
                from .depth import ladder_tree
                ops, tq = ladder_tree(qs)
                for c, t in ops:
                    gates.append(('cx', (c, t), ()))
                gates.append((phase_gate, (tq,), (a,)))
                for c, t in reversed(ops):
                    gates.append(('cx', (c, t), ()))
                continue
            tq = qs[-1]
            for c in qs[:-1]:
                gates.append(('cx', (c, tq), ()))
            gates.append((phase_gate, (tq,), (a,)))
            for c in reversed(qs[:-1]):
                gates.append(('cx', (c, tq), ()))
        else:
            raise ValueError(t)
    return Circ(n, gates, gph, params, measures, ncl, rec)


# ============================================================================================ Qiskit
_QK_ALIAS = {'cnot': 'cx', 'phase': 'p', 'toffoli': 'ccx', 'i': 'id'}


def std_name(op):
    """-> the qoptct.rot gate name if `op` is EXACTLY a standard Qiskit library gate (exact class, and for controlled
    gates the default ctrl_state), else None.  The NAME of an instruction proves nothing: a user Gate('t') with its own
    definition is not the library T (FIX6 / AUD6 H1)."""
    cls = getattr(op, 'base_class', type(op))
    nm = _qk_rev().get(cls)
    if nm is None:
        return None
    nc = getattr(op, 'num_ctrl_qubits', None)
    if nc is not None and getattr(op, 'ctrl_state', None) not in (None, (1 << nc) - 1):
        return None
    if GATES[nm][1] != op.num_qubits:
        return None
    return nm


_QK_REV = {}


def _qk_rev():
    if not _QK_REV:
        for k, c in _qk_classes().items():
            _QK_REV[c] = k
    return _QK_REV


def _special_kind(op):
    """barrier / measure / reset / delay / global_phase by EXACT class (never by name), else None."""
    if not _QK_SPECIAL:
        from qiskit.circuit import Barrier, Delay, Measure, Reset
        _QK_SPECIAL.update({Barrier: 'barrier', Measure: 'measure', Reset: 'reset', Delay: 'delay'})
        try:
            from qiskit.circuit.library import GlobalPhaseGate
            _QK_SPECIAL[GlobalPhaseGate] = 'global_phase'
        except ImportError:
            pass
    return _QK_SPECIAL.get(getattr(op, 'base_class', type(op)))


_QK_SPECIAL = {}


def is_standard_gate_class(op):
    """True if the class of `op` is exactly a class of qiskit.circuit.library.standard_gates (the class object found in that
    module under its own name, not merely a class that names the module)."""
    import sys
    cls = getattr(op, 'base_class', type(op))
    mod = getattr(cls, '__module__', None) or ''
    if not mod.startswith('qiskit.circuit.library.standard_gates'):
        return False
    return getattr(sys.modules.get(mod), getattr(cls, '__name__', ''), None) is cls


def has_own_matrix(op):
    """True if Qiskit can give this instruction a matrix without its definition (__array__, or a to_matrix of its own):
    qiskit.quantum_info.Operator then uses that matrix, not the definition."""
    if hasattr(op, '__array__'):
        return True
    from qiskit.circuit import Gate
    return getattr(type(op), 'to_matrix', Gate.to_matrix) is not Gate.to_matrix


def own_matrix_gate(circ, depth=0):
    """Name of the first instruction of `circ` -- searched through the definitions of plain gates, the base gates of controlled /
    annotated gates and the blocks of control flow -- that carries its OWN MATRIX, which may differ from its definition:
    UnitaryGate, PauliEvolutionGate, `pow(x) @ gate` of OpenQASM 3 (read by Qiskit as a UnitaryGate), library composites, user
    classes with __array__ / to_matrix.  None if there is none.  Qiskit computes with the matrix of such a gate, so a proof
    about its definition is not a proof about the circuit (AUD8, AUD9-H1): no caller may replace such a gate by its definition
    and then hand out a rigorous label.  Fine (their matrix is their definition up to rounding of about 1e-15): the classes of
    qiskit.circuit.library.standard_gates and the gates defined in an OpenQASM 2 file (the reader computes their matrix from the
    definition).  barrier / measure / reset / delay are recognised by exact class, never by name.  Anything that cannot be
    inspected counts as such a gate."""
    try:
        from qiskit.qasm2.parse import _DefinedGate
    except Exception:
        _DefinedGate = None
    if depth > 64:
        return 'nested too deep'
    for ins in circ.data:
        op = ins.operation
        try:
            if _special_kind(op) is not None or is_standard_gate_class(op):
                continue
            if has_own_matrix(op) and (_DefinedGate is None or type(op) is not _DefinedGate):
                return str(op.name)
            subs = []
            for attr in ('base_gate', 'base_op'):
                b = getattr(op, attr, None)
                if b is not None:
                    from qiskit import QuantumCircuit
                    w = QuantumCircuit(b.num_qubits, getattr(b, 'num_clbits', 0))
                    w.append(b, list(range(b.num_qubits)), list(range(getattr(b, 'num_clbits', 0))))
                    subs.append(w)
            subs.extend(getattr(op, 'blocks', None) or ())
            d = getattr(op, 'definition', None)
            if d is not None:
                subs.append(d)
        except Exception:
            return str(getattr(op, 'name', '?'))
        for s in subs:
            r = own_matrix_gate(s, depth + 1)
            if r:
                return r
    return None


def expand_custom(qc):
    """qc with every non-library instruction (user Gate, any gate that is not an exact library class) replaced by its
    Qiskit definition, recursively down to library classes; qc itself if nothing to expand.  An instruction that
    cannot be expanded (no definition, condition, classical bits, control flow) -> Unsupported.  FIX9 (AUD9-H1): a gate
    that carries its own matrix (own_matrix_gate) is never replaced by its definition -> Unsupported."""
    def std(op):
        return _special_kind(op) is not None or std_name(op) is not None
    if all(std(i.operation) for i in qc.data):
        return qc
    bad = own_matrix_gate(qc)
    if bad:
        raise Unsupported('gate with its own matrix (its definition may differ from the matrix): %s' % bad)
    out = qc.copy_empty_like()

    def walk(circ, qmap, cmap, depth):
        if depth > 64:
            raise Unsupported('gate definitions nested too deep')
        for ins in circ.data:
            op = ins.operation
            qs = [qmap[circ.find_bit(q).index] for q in ins.qubits]
            cs = [cmap[circ.find_bit(c).index] for c in ins.clbits]
            if std(op):
                out.append(op, qs, cs)
                continue
            if cs or getattr(op, 'condition', None) is not None or getattr(op, 'blocks', None):
                raise Unsupported('unsupported instruction: %s' % op.name)
            d = getattr(op, 'definition', None)
            if d is None:
                raise Unsupported('gate without definition and not a library gate: %s' % op.name)
            out.global_phase = out.global_phase + d.global_phase
            walk(d, qs, cs, depth + 1)
    walk(qc, list(out.qubits), list(out.clbits), 0)
    return out


def from_qiskit_circ(qc, snap=True, terminal_measure='error'):
    """QuantumCircuit (Parameters allowed) -> Circ.  Final measurements as in `loads`; barrier is ignored and counted.
    Gates are recognised by their CLASS (std_name); any other gate (a user gate that merely has a library name too)
    is Unsupported (a wall).  expand_custom(qc) is available for callers that want the definitions instead."""
    from .angle import from_qiskit_param
    rec = {}
    gates, meas = [], []
    last = {}
    for ins in qc.data:
        op = ins.operation
        name = _special_kind(op) or std_name(op) or ('?' + op.name)
        if name == 'barrier':
            rec['n_barrier'] = rec.get('n_barrier', 0) + 1
            continue
        qs = tuple(qc.find_bit(q).index for q in ins.qubits)
        if name == 'measure':
            if terminal_measure == 'error':
                raise Unsupported('measurement (pass terminal_measure="keep" to accept final measurements)')
            meas.append((qs[0], qc.find_bit(ins.clbits[0]).index, len(gates)))
            continue
        if name in ('reset', 'delay') or getattr(op, 'condition', None) or getattr(op, 'blocks', None) is not None \
                and name in ('if_else', 'for_loop', 'while_loop', 'switch_case'):
            raise Unsupported('unsupported instruction: %s' % name)
        if ins.clbits:
            raise Unsupported('instruction with classical bits: %s' % name)
        if name == 'global_phase':
            gates.append(('gphase', (), (from_qiskit_param(op.params[0], snap, rec),)))
            continue
        if name not in GATES:
            raise Unsupported('gate not supported by qoptct.rot: %s' % op.name)
        npar, nq = GATES[name]
        if len(op.params) != npar or len(qs) != nq:
            raise Unsupported('unexpected arity of %s' % op.name)
        gates.append((name, qs, tuple(from_qiskit_param(p, snap, rec) for p in op.params)))
    for q, c, pos in meas:
        pass
    gph = from_qiskit_param(qc.global_phase, snap, rec) if qc.global_phase else Ang()
    glist = []
    for g in gates:
        if g[0] == 'gphase':
            gph = gph + g[2][0]
        else:
            glist.append(g)
    # terminal check: nothing touches a measured qubit afterwards (positions refer to `gates` before the removal of
    # gphase entries, so recompute on the original instruction order)
    seen_meas = set()
    for ins in qc.data:
        nm = _special_kind(ins.operation) or 'gate'
        qs = [qc.find_bit(q).index for q in ins.qubits]
        if nm == 'measure':
            if qs[0] in seen_meas:
                raise Unsupported('qubit %d is measured twice' % qs[0])
            seen_meas.add(qs[0])
        elif nm not in ('barrier', 'global_phase') and any(q in seen_meas for q in qs):
            raise Unsupported('mid-circuit measurement of qubit %d (only final measurements are supported)'
                              % [q for q in qs if q in seen_meas][0])
    params = {p.name: 'float[64]' for p in qc.parameters}
    measures = [(q, c) for q, c, _ in meas]
    if meas:
        rec['n_final_measure'] = len(meas)
    return Circ(qc.num_qubits, glist, gph, params, measures, (max(c for _, c in measures) + 1) if measures else 0, rec)


_QK_CLASS = {}


def _qk_classes():
    if _QK_CLASS:
        return _QK_CLASS
    import qiskit.circuit.library as L
    for nm, cn in [('id', 'IGate'), ('x', 'XGate'), ('y', 'YGate'), ('z', 'ZGate'), ('h', 'HGate'), ('s', 'SGate'),
                   ('sdg', 'SdgGate'), ('t', 'TGate'), ('tdg', 'TdgGate'), ('sx', 'SXGate'), ('sxdg', 'SXdgGate'),
                   ('p', 'PhaseGate'), ('u1', 'U1Gate'), ('rx', 'RXGate'), ('ry', 'RYGate'), ('rz', 'RZGate'),
                   ('u2', 'U2Gate'), ('r', 'RGate'), ('u', 'UGate'), ('u3', 'U3Gate'), ('cx', 'CXGate'),
                   ('cy', 'CYGate'), ('cz', 'CZGate'), ('ch', 'CHGate'), ('swap', 'SwapGate'), ('cs', 'CSGate'),
                   ('csdg', 'CSdgGate'), ('csx', 'CSXGate'), ('dcx', 'DCXGate'), ('iswap', 'iSwapGate'),
                   ('cp', 'CPhaseGate'), ('cu1', 'CU1Gate'), ('crx', 'CRXGate'), ('cry', 'CRYGate'),
                   ('crz', 'CRZGate'), ('rxx', 'RXXGate'), ('ryy', 'RYYGate'), ('rzz', 'RZZGate'),
                   ('cu3', 'CU3Gate'), ('cu', 'CUGate'), ('ccx', 'CCXGate'), ('ccz', 'CCZGate'),
                   ('cswap', 'CSwapGate')]:
        cls = getattr(L, cn, None)
        if cls is not None:
            _QK_CLASS[nm] = cls
    return _QK_CLASS


def _eval_opaque(text, symbols):
    """Opaque atom (sympy srepr) -> ParameterExpression built from Parameter objects."""
    import ast
    import sympy
    e = sympy.sympify(text)
    s = str(e)
    tree = ast.parse(s, mode='eval')

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.BinOp):
            a, b = ev(n.left), ev(n.right)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Div):
                return a / b
            if isinstance(n.op, ast.Pow):
                return a ** b
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return -ev(n.operand)
        if isinstance(n, ast.Constant):
            return n.value
        if isinstance(n, ast.Name):
            if n.id == 'pi':
                return math.pi
            return symbols[n.id]
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and len(n.args) == 1:
            f, a = n.func.id, ev(n.args[0])
            fn = {'sin': 'sin', 'cos': 'cos', 'tan': 'tan', 'exp': 'exp', 'log': 'log', 'asin': 'arcsin',
                  'acos': 'arccos', 'atan': 'arctan'}.get(f)
            if f == 'sqrt':
                return a ** 0.5
            if fn is not None:
                return getattr(a, 'arcsin' if fn == 'arcsin' else fn)() if hasattr(a, fn) else getattr(math, f)(a)
        raise Unsupported('cannot rebuild the opaque expression %s as a Qiskit parameter expression' % s)
    return ev(tree)


def to_qiskit_circ(circ, symbols=None, wrec=None):
    """Circ -> QuantumCircuit.  Parameters become Qiskit Parameters (symbols: name -> Parameter, created if missing);
    numeric angles are floats (pi coefficient * math.pi); wrec['inexact_terms'] counts the terms whose value is not
    exactly representable that way (a non-dyadic multiple of pi, a coefficient that is not a float)."""
    from qiskit import QuantumCircuit
    from qiskit.circuit import Parameter
    wrec = wrec if wrec is not None else {}
    symbols = dict(symbols or {})
    for k in sorted(set(circ.params) | {a[2:] for a in circ.param_atoms() if a.startswith('p:')}):
        symbols.setdefault(k, Parameter(k))
    cls = _qk_classes()

    def val(A):
        parts = []
        for k in sorted(A.c):
            c = A.c[k]
            if k != 'pi' and Fraction(float(c)) != c or k == 'pi' and c.denominator & (c.denominator - 1):
                wrec['inexact_terms'] = wrec.get('inexact_terms', 0) + 1     # coefficient not a float / pi-multiple not dyadic
            if k == 'pi':
                parts.append(float(c) * math.pi)
                wrec['float_pi_terms'] = wrec.get('float_pi_terms', 0) + 1
            elif k == 'rad':
                parts.append(float(c))
            elif k.startswith('p:'):
                parts.append(float(c) * symbols[k[2:]])
            else:
                parts.append(float(c) * _eval_opaque(k[2:], symbols))
        if not parts:
            return 0.0
        s = parts[0]
        for p in parts[1:]:
            s = s + p
        return s
    qc = QuantumCircuit(circ.n, circ.ncl) if circ.measures else QuantumCircuit(circ.n)
    for name, qs, angs in circ.gates:
        if name not in cls:
            raise Unsupported('this Qiskit version has no gate class for %s' % name)
        qc.append(cls[name](*[val(a) for a in angs]), list(qs))
    for q, c in circ.measures:
        qc.measure(q, c)
    if circ.gphase.c:
        qc.global_phase = val(circ.gphase)
    return qc
