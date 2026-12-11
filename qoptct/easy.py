# SPDX-License-Identifier: Apache-2.0
"""qoptct.easy -- one entry point for circuits with arbitrary gates (OpenQASM 2/3 files, Qiskit circuits).

    qoptct optimize in.qasm -o out.qasm                      # logical optimization
    qoptct optimize in.qasm -o out.qasm --target ibm_torino  # compile for a chip model (calibration snapshot, offline)

    from qoptct import optimize
    out, report = optimize(qc)            # qc: QuantumCircuit, a path, or OpenQASM text
    print(report)                         # short human summary; report is also a dict

This module is a ROUTER and a REPORTER.  It proves nothing itself and never upgrades a label:

* no target: the candidates are `rot optimize --best` (qoptct.rot.best; with --effort fast the plain `rot optimize`)
  and, for small circuits that consist mostly of rotations, `rot pauli` in its `auto` mode.  Every candidate comes
  with the label its own prover gave (PROVED / PROVED-WITHIN-EPS against the input text).  The router only chooses
  among proved candidates by (CX, depth) counted in one basis, and returns the INPUT when nothing proved is better.
* target / coupling map: `qoptct.hw.compile_hw` (label proved-within-eps / checked-qcec / checked-numeric).

A QuantumCircuit is first written as OpenQASM 2 text by an exact writer whose result is read back by Qiskit and
compared with the circuit instruction by instruction (same gate class, same wires, bit-identical angles); only
then is the text pipeline used.  A circuit that cannot be written that way (free parameters, gates outside the
table) is handled by QoptRotPass, which works on the Qiskit objects directly and treats unknown gates as walls.
"""
import json
import os
import sys
import time

__all__ = ['optimize', 'optimize_text', 'Report', 'EasyError', 'QoptEasyPass', 'pass_manager', 'main']

EXIT_OK, EXIT_NOT_PROVED, EXIT_INPUT = 0, 2, 3
MAX_GATES = 200000            # larger inputs are refused unless max_gates is raised (structural, not a time limit)
PAULI_MAX_QUBITS = 12         # default effort: `rot pauli` auto only up to this width ...
PAULI_MAX_GATES = 3000        # ... and this many gates ...
PAULI_MIN_ROT = 0.10          # ... and only when at least this share of the gates are arbitrary rotations
CROSS_MAX_QUBITS = 10         # numeric sanity check (NOT a proof) only up to this width ...
CROSS_MAX_GATES = 20000       # ... and this many gates
EFFORTS = ('fast', 'default', 'max')

# status of the easy report -> (headline, explanation).  Only PROVED and PROVED-WITHIN-EPS are proofs.
STATUS_TEXT = {
    'PROVED': ('PROVED',
               'The output is equal to the input for every input state (exact proof, up to a global phase).'),
    'PROVED-WITHIN-EPS': ('PROVED WITHIN EPS',
                          'The output equals the input up to a rigorous error bound (operator norm, up to a global '
                          'phase). This is a proof of closeness, not of exact equality.'),
    'UNCHANGED': ('UNCHANGED',
                  'Nothing better was found: the input itself is returned (equal by construction, nothing to prove). '
                  'This does not mean the input is optimal.'),
    'NOT-PROVED': ('NOT PROVED',
                   'No result could be proved equal to the input, so the input itself is returned unchanged.'),
    'CHECKED': ('CHECKED, NOT PROVED',
                'The result passed a check that is not a proof (see "check" below).'),
}
HW_LABEL_TEXT = {
    'proved-exact': 'exact proof against the logical circuit, with the qubit layout',
    'proved-within-eps': 'rigorous bound 1e-9 (operator norm, up to a global phase) against the logical circuit, with the '
                         'qubit layout',
    'checked-qcec': 'MQT QCEC answers "equivalent" (floating point, tolerance about 1e-8): a strong check, NOT a proof',
    'checked-numeric': 'random input states agree numerically: a check, NOT a proof',
}


class EasyError(ValueError):
    """A problem the user can fix (bad file, unsupported input, unknown target ...).  `hint` says what to do;
    `code` is the exit code of the command line (3 = input / usage error, 2 = nothing verified)."""

    def __init__(self, message, hint=None, code=EXIT_INPUT):
        super().__init__(message)
        self.message = message
        self.hint = hint
        self.code = code

    def __str__(self):
        return self.message + ('\n  hint: ' + self.hint if self.hint else '')


class Report(dict):
    """Result report of `optimize`: a dict (JSON-serialisable) whose str() is the short human summary."""

    @property
    def proved(self):
        """True only for a proof (PROVED or PROVED-WITHIN-EPS)."""
        return self.get('status') in ('PROVED', 'PROVED-WITHIN-EPS')

    def summary(self):
        return _summary(self)

    def __str__(self):
        return _summary(self)


def _pct(a, b):
    if a is None or b is None or not a:
        return ''
    d = 100.0 * (b - a) / a
    return '   (%+.1f %%)' % d if b != a else '   (no change)'


def _summary(r):
    L = []
    io = r.get('input_name') or 'circuit'
    L.append('qoptct optimize: %s%s' % (io, (' -> ' + r['output_name']) if r.get('output_name') else ''))
    L.append('  qubits       : %s' % r.get('qubits'))
    L.append('  route        : %s' % r.get('route'))
    b, a = r.get('before') or {}, r.get('after') or {}
    if r.get('mode') == 'hw':
        L.append('  target       : %s' % r.get('target'))
        L.append('  input        : %s two-qubit gates, depth %s (logical circuit, all-to-all, counted in {cx, u})'
                 % (b.get('cx'), b.get('depth')))
        L.append('  compiled     : %s two-qubit gates, two-qubit depth %s, depth %s (on the chip, native gates, routing included)'
                 % (a.get('twoq'), a.get('depth2q'), a.get('depth')))
        ref = r.get('reference')
        if ref:
            L.append('  Qiskit level 3 on the same target, for comparison: %s two-qubit gates, two-qubit depth %s, depth %s'
                     % (ref.get('twoq'), ref.get('depth2q'), ref.get('depth')))
        if a.get('fid') is not None and r.get('fidelity_is_model', True):
            L.append('  model fidelity: %.4f%s  (estimate from the stored calibration data, not a measurement)'
                     % (a['fid'], (' (Qiskit level 3: %.4f)' % ref['fid']) if ref and ref.get('fid') is not None else ''))
    else:
        L.append('  CX gates     : %s -> %s%s' % (b.get('cx'), a.get('cx'), _pct(b.get('cx'), a.get('cx'))))
        L.append('  depth        : %s -> %s%s' % (b.get('depth'), a.get('depth'), _pct(b.get('depth'), a.get('depth'))))
        L.append('                 (both circuits counted the same way: rewritten to {cx, u}, a swap = 3 CX)')
    head, expl = STATUS_TEXT.get(r.get('status'), (str(r.get('status')), ''))
    L.append('  status       : %s' % head)
    L.append('                 %s' % expl)
    if r.get('status') == 'PROVED-WITHIN-EPS':
        L.append('  error bound  : <= %s   (allowed eps: %s)' % (r.get('bound'), r.get('eps')))
    elif r.get('status') == 'PROVED':
        if r.get('bound') not in (None, 0, '0'):
            L.append('  error bound  : <= %s   (the proof is exact; this is only the rounding when decimal angles are '
                     'read as floats)' % r.get('bound'))
        else:
            L.append('  error bound  : 0 (exact)')
    if r.get('status') == 'CHECKED' or r.get('mode') == 'hw':
        L.append('  check        : %s (label %s)' % (HW_LABEL_TEXT.get(r.get('label'), r.get('label')), r.get('label')))
    if r.get('why'):
        L.append('  reason       : %s' % r['why'])
    cc = r.get('cross_check')
    if cc:
        L.append('  cross-check  : %s' % cc.get('text'))
    for n in r.get('notes') or []:
        L.append('  note         : %s' % n)
    if r.get('output_file'):
        L.append('  output file  : %s' % r['output_file'])
    if r.get('mode') == 'hw' and r.get('init_map') is not None:
        L.append('  layout       : logical qubit i starts on physical qubit init_map[i] and is read out on final_map[i]')
        L.append('                 init_map  = %s' % r['init_map'])
        L.append('                 final_map = %s' % r['final_map'])
    if r.get('time') is not None:
        L.append('  time         : %.1f s' % r['time'])
    return '\n'.join(L)


# ----------------------------------------------------------------------------------------------- reading the input
def _looks_like_qasm(text):
    from .stdgate import strip_comments
    return strip_comments(text).lstrip().startswith('OPENQASM')


def _read_file(path):
    path = os.fspath(path)
    if os.path.isdir(path):
        raise EasyError('the input is a directory, not a circuit file: %s' % path)
    try:
        with open(path, encoding='utf-8') as fh:
            return fh.read()
    except FileNotFoundError:
        raise EasyError('input file not found: %s' % path, 'check the path; the command expects an OpenQASM 2 or 3 file '
                        '(.qasm) or a Feynman .qc file') from None
    except UnicodeDecodeError:
        raise EasyError('the input file is not text (cannot be decoded as UTF-8): %s' % path,
                        'the command expects an OpenQASM 2 or 3 text file; a .qpy file can be loaded with '
                        'qiskit.qpy.load and passed to qoptct.optimize(circuit)') from None
    except OSError as e:
        raise EasyError('cannot read the input file %s: %s' % (path, e.strerror or e)) from None


def _friendly(e, text=''):
    """Unsupported / QasmError of the readers -> EasyError with a hint."""
    msg = str(e).strip().splitlines()[0] if str(e).strip() else type(e).__name__
    low = msg.lower()
    if 'missing openqasm header' in low:
        if not text.strip():
            return EasyError('the input is empty', 'the file must start with `OPENQASM 2.0;` or `OPENQASM 3.0;`')
        return EasyError('the input is not an OpenQASM file (no `OPENQASM` header in the first statement)',
                         'the file must start with `OPENQASM 2.0;` or `OPENQASM 3.0;`; for a Feynman circuit use the '
                         'file extension .qc')
    if 'opaque' in low:
        return EasyError('the circuit uses an opaque gate (a gate without a definition): ' + msg,
                         'qoptct cannot know what an opaque gate does; give it a body: `gate name a { ... }`')
    if 'gate with its own matrix' in low:
        return EasyError('the circuit has a gate that carries its own matrix; nothing can be proved about it here: ' + msg,
                         'Qiskit computes with the matrix of such a gate and its definition may differ from that matrix; '
                         'write the gate out with standard gates (in Qiskit: qc.decompose(); the proof is then about the '
                         'decomposed circuit)', code=EXIT_NOT_PROVED)
    if 'unsupported gate' in low or 'not supported by qoptct.rot' in low or 'without definition' in low:
        return EasyError('the circuit uses a gate that is neither a standard gate nor defined in the file: ' + msg,
                         'define it in the file (`gate name(params) qubits { ... }`), or in Qiskit give the gate a '
                         '`definition`, or decompose it first: qc.decompose() / transpile(qc, basis_gates=[...])')
    if 'mid-circuit measurement' in low or '(reset)' in low or '(if)' in low or 'unsupported instruction' in low \
            or 'classical bits' in low or 'unsupported statement' in low:
        return EasyError('the circuit is not a unitary circuit with final measurements only: ' + msg,
                         'mid-circuit measurements, resets and classically controlled gates are not supported by '
                         '`optimize`; in Qiskit, QoptRotPass optimizes the unitary parts between them')
    return EasyError('cannot read the circuit: ' + msg,
                     'check the OpenQASM syntax (every statement ends with `;`, registers are declared before use)')


def _parse(text):
    """Our reading of the text (final measurements kept).  -> qoptct.rot.qasm.Circ; EasyError on anything unreadable."""
    from .rot.circuit import Unsupported
    from .rot.qasm import QasmError, loads
    try:
        return loads(text, terminal_measure='keep')
    except (Unsupported, QasmError) as e:
        raise _friendly(e, text) from None
    except RecursionError:
        raise EasyError('cannot read the circuit: expressions or gate definitions are nested too deeply') from None


def _count_text(text):
    """(CX, depth, gates) of a text, one counting basis for input and output (rot.depth.count_text); None if it cannot
    be counted (then nothing is compared by these numbers)."""
    try:
        from qiskit import transpile
        from .rot.blocks import read_text
        q0 = read_text(text)
        q = transpile(q0, basis_gates=['cx', 'u'], optimization_level=0)
        return dict(cx=int(q.count_ops().get('cx', 0)), depth=int(q.depth()), gates=int(q0.size()))
    except Exception:
        return None


def _count_circuit(qc):
    try:
        from qiskit import transpile
        q = transpile(qc, basis_gates=['cx', 'u'], optimization_level=0)
        return dict(cx=int(q.count_ops().get('cx', 0)), depth=int(q.depth()), gates=int(qc.size()))
    except Exception:
        return None


# ------------------------------------------------------------------------------- QuantumCircuit -> exact OpenQASM 2
# our gate name (exact Qiskit class, qoptct.rot.qasm.std_name) -> name in Qiskit's legacy qelib1.inc.  A wrong entry
# cannot produce a wrong answer: the written text is read back by Qiskit and compared class by class (see exact_text).
_Q2_NAMES = ('id x y z h s sdg t tdg sx sxdg p u1 rx ry rz u2 u u3 cx cy cz ch swap csx cp cu1 crx cry crz rxx rzz '
             'cu3 cu ccx cswap').split()


class _NoExactText(Exception):
    """The circuit cannot be written as OpenQASM 2 text that Qiskit reads back as exactly the same instructions."""


def _fmt_angle(x):
    import math
    try:
        from qiskit.circuit import ParameterExpression
        if isinstance(x, ParameterExpression):
            if x.parameters:
                raise _NoExactText('free parameter %s' % sorted(p.name for p in x.parameters)[0])
            x = x.numeric()
    except ImportError:
        pass
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        try:
            import numpy as np
            if isinstance(x, (np.floating, np.integer)):
                x = float(x)
            else:
                raise _NoExactText('angle of type %s' % type(x).__name__)
        except ImportError:
            raise _NoExactText('angle of type %s' % type(x).__name__)
    x = float(x)
    if not math.isfinite(x):
        raise _NoExactText('angle is not finite')
    s = repr(abs(x))                       # shortest decimal text that reads back as the same double
    if 'e' in s:
        m, e = s.split('e')
        s = (m if '.' in m else m + '.0') + 'e' + e
    elif '.' not in s:
        s += '.0'
    return ('-' if (x < 0 or (x == 0 and math.copysign(1.0, x) < 0)) else '') + s


def _same_instructions(a, b):
    """Are the circuits a and b the same list of instructions: same exact class, same wires, bit-identical float angles?
    -> None if yes, else a short reason.  Barriers and global-phase instructions of `a` are skipped (the text has none)."""
    import struct
    from .rot.qasm import _special_kind, std_name
    if a.num_qubits != b.num_qubits or a.num_clbits != b.num_clbits:
        return 'different registers'
    da = [i for i in a.data if _special_kind(i.operation) not in ('barrier', 'global_phase')]
    db = list(b.data)
    if len(da) != len(db):
        return 'different number of instructions'
    for k, (x, y) in enumerate(zip(da, db)):
        ox, oy = x.operation, y.operation
        kx, ky = _special_kind(ox), _special_kind(oy)
        if kx != ky:
            return 'instruction %d differs' % k
        if kx is None:
            nx, ny = std_name(ox), std_name(oy)
            if nx is None or nx != ny or getattr(ox, 'base_class', type(ox)) is not getattr(oy, 'base_class', type(oy)):
                return 'instruction %d: gate class differs (%s)' % (k, ox.name)
        elif kx != 'measure':
            return 'instruction %d: %s' % (k, kx)
        if [a.find_bit(q).index for q in x.qubits] != [b.find_bit(q).index for q in y.qubits] \
                or [a.find_bit(c).index for c in x.clbits] != [b.find_bit(c).index for c in y.clbits]:
            return 'instruction %d: wires differ' % k
        if len(ox.params) != len(oy.params):
            return 'instruction %d: parameters differ' % k
        for p, q in zip(ox.params, oy.params):
            try:
                if struct.pack('<d', float(p)) != struct.pack('<d', float(q)):
                    return 'instruction %d: an angle is not read back bit for bit (%r, %r)' % (k, p, q)
            except TypeError:
                return 'instruction %d: non-numeric parameter' % k
    return None


def exact_text(qc):
    """QuantumCircuit -> (OpenQASM 2 text, expanded circuit, notes).  User gates are replaced by their definitions
    (qoptct.rot.qasm.expand_custom: a gate is standard only by its exact Qiskit class, never by its name).  The text is
    read back by the standard reader and must be the same instruction list bit for bit, else _NoExactText."""
    from .rot.circuit import Unsupported
    from .rot.qasm import _special_kind, expand_custom, std_name
    from .stdgate import qiskit_read
    notes = []
    try:
        c = expand_custom(qc)
    except Unsupported as e:
        raise _friendly(e) from None
    if c is not qc:
        notes.append('user-defined gates were replaced by their definitions')
    lines = ['OPENQASM 2.0;', 'include "qelib1.inc";', 'qreg q[%d];' % c.num_qubits]
    if c.num_clbits:
        lines.append('creg c[%d];' % c.num_clbits)
    nbar = 0
    for ins in c.data:
        op = ins.operation
        kind = _special_kind(op)
        qs = [c.find_bit(q).index for q in ins.qubits]
        if kind == 'barrier':
            nbar += 1
            continue
        if kind == 'global_phase':
            continue
        if getattr(op, 'condition', None) is not None:
            raise _NoExactText('classically controlled instruction')
        if kind == 'measure':
            lines.append('measure q[%d] -> c[%d];' % (qs[0], c.find_bit(ins.clbits[0]).index))
            continue
        if kind is not None or ins.clbits:
            raise _friendly(Unsupported('unsupported instruction: %s' % (kind or op.name)))
        name = std_name(op)
        if name is None:
            raise _friendly(Unsupported('unsupported gate: %s' % op.name))
        if name not in _Q2_NAMES:
            raise _NoExactText('gate %s has no name in qelib1.inc' % name)
        prm = ('(' + ','.join(_fmt_angle(p) for p in op.params) + ')') if op.params else ''
        lines.append('%s%s %s;' % (name, prm, ','.join('q[%d]' % q for q in qs)))
    text = '\n'.join(lines) + '\n'
    try:
        back, _ = qiskit_read(text)
    except Exception as e:
        raise _NoExactText('Qiskit does not read the written text: %s' % type(e).__name__) from None
    why = _same_instructions(c, back)
    if why is not None:
        raise _NoExactText(why)
    if nbar:
        notes.append('%d barrier(s) removed (gates may be merged or cancelled across a barrier)' % nbar)
    return text, c, notes


# -------------------------------------------------------------------------------------------- logical optimization
def _bound_of(rep):
    """Error bound text of a pipeline report: the certified total for PROVED-WITHIN-EPS, the reader tolerance for PROVED."""
    if rep.get('status') == 'PROVED-WITHIN-EPS':
        return rep.get('bound_upper')
    d = rep.get('reader_discrepancy')
    return ('%.3g' % d) if d else '0'


def _cross_check(text, out_text, n, tol):
    """Numeric sanity check, NOT a proof: both texts as matrices (Qiskit's reading, final measurements removed) agree up
    to a global phase within tol.  -> dict(ok=True|False|None, text=...).  None: not applicable (too wide, parameters)."""
    try:
        import numpy as np
        from qiskit.quantum_info import Operator
        from .rot.blocks import read_text
        a = read_text(text)
        b = read_text(out_text)
        if a.parameters or b.parameters:
            return dict(ok=None, text='skipped (free parameters)')
        if n > CROSS_MAX_QUBITS or a.size() > CROSS_MAX_GATES:
            return dict(ok=None, text='skipped (more than %d qubits or %d gates)' % (CROSS_MAX_QUBITS, CROSS_MAX_GATES))
        A = Operator(a.remove_final_measurements(inplace=False)).data
        B = Operator(b.remove_final_measurements(inplace=False)).data
        if A.shape != B.shape:
            return dict(ok=False, text='FAILED: different sizes')
        k = int(np.argmax(np.abs(A)))
        if abs(B.flat[k]) < 1e-12:
            return dict(ok=False, text='FAILED: the matrices differ')
        ph = B.flat[k] / A.flat[k]
        ph = ph / abs(ph)
        d = float(np.max(np.abs(B - ph * A)))
        if d <= tol:
            return dict(ok=True, distance=d, text='the two circuits agree as matrices (largest entry difference %.1e; a '
                        'numeric sanity check, not a proof)' % d)
        return dict(ok=False, distance=d, text='FAILED: the matrices differ by %.3e' % d)
    except Exception as e:
        return dict(ok=None, text='skipped (%s)' % type(e).__name__)


def _want_pauli(c, effort, pauli):
    if pauli is not None:
        return bool(pauli)
    if effort == 'fast':
        return False
    if effort == 'max':
        return True
    try:
        from .rot.cli import counts
        n, prims = c.prims()
        cnt = counts(prims)
        return (c.n <= PAULI_MAX_QUBITS and len(c.gates) <= PAULI_MAX_GATES
                and cnt['arbitrary'] >= PAULI_MIN_ROT * max(1, len(c.gates)))
    except Exception:
        return False


def optimize_text(text, eps='1e-9', effort='default', budget=None, pauli=None, max_gates=MAX_GATES, cross_check=True):
    """OpenQASM 2/3 text -> (output text, Report).  The output text is the INPUT text itself (same object) when nothing
    proved is better.  Raises EasyError for unreadable / unsupported input."""
    from .rot.circuit import Unsupported
    from .rot.cli import objective_key, optimize_text as rot_optimize_text, pauli_text
    from .rot.epsilon import to_fraction
    from .rot.qasm import QasmError
    if effort not in EFFORTS:
        raise EasyError('unknown effort %r' % (effort,), 'use one of: ' + ', '.join(EFFORTS))
    try:
        if not 0 < to_fraction(str(eps)) <= 1:
            raise ValueError
    except Exception:
        raise EasyError('eps must be a positive decimal number such as 1e-9, got %r' % (eps,)) from None
    eps = str(eps)
    t0 = time.time()
    if not isinstance(text, str):
        raise EasyError('expected OpenQASM text')
    if not _looks_like_qasm(text):
        raise _friendly(QasmError('missing OPENQASM header'), text)
    c = _parse(text)
    if len(c.gates) > max_gates:
        raise EasyError('the circuit is too large for the default limits: %d gates (limit %d)' % (len(c.gates), max_gates),
                        'raise the limit with --max-gates N (Python: max_gates=N); expect minutes to hours and several GB '
                        'of memory; --effort fast is the cheapest mode')
    if budget is None:
        budget = 300.0 if effort == 'max' else 60.0
    rep = Report(mode='logical', qubits=c.n, eps=eps, effort=effort, notes=[], tried=[])
    if c.params:
        rep['parameters'] = sorted(c.params)
    if c.rec.get('n_barrier'):
        rep['notes'].append('%d barrier(s) in the input are not kept (gates may be merged or cancelled across a barrier)'
                            % c.rec['n_barrier'])
    before = _count_text(text)
    rep['before'] = before or {}
    cands = []          # (name, out_text, pipeline report)

    def run(name, f):
        try:
            o, r = f()
        except (Unsupported, QasmError) as e:
            raise _friendly(e, text) from None
        except MemoryError:
            raise EasyError('out of memory while optimizing', 'use --effort fast, or split the circuit') from None
        except RecursionError:
            rep['tried'].append(dict(route=name, status='FAILED', why='recursion limit'))
            return None
        st = r.get('status')
        rep['tried'].append(dict(route=name, status=st, label=r.get('verification'), stage=r.get('stage'),
                                 why=r.get('why'), time=r.get('time')))
        if o is not None and st in ('PROVED', 'PROVED-WITHIN-EPS') and o != text:
            cands.append((name, o, r))
        return r

    if effort == 'fast':
        first = run('rot optimize', lambda: rot_optimize_text(text, None, budget))
    else:
        from .rot.best import optimize_best_text
        first = run('rot optimize --best', lambda: optimize_best_text(text, None, budget, eps))
    if _want_pauli(c, effort, pauli):
        run('rot pauli (auto)', lambda: pauli_text(text, None, budget, False, 120.0 if effort == 'max' else 30.0,
                                                    objective='auto'))
    # choice among PROVED candidates: by (CX, depth) in the one counting basis; never worse than the input
    best = None
    for name, o, r in cands:
        cnt = _count_text(o)
        if cnt is None or before is None:
            continue
        if cnt['cx'] > before['cx'] or (cnt['cx'] == before['cx'] and cnt['depth'] > before['depth']):
            continue
        if (cnt['cx'], cnt['depth']) == (before['cx'], before['depth']) and cnt['gates'] >= before['gates']:
            continue
        if r.get('status') == 'PROVED-WITHIN-EPS':
            try:
                if to_fraction(str(r.get('bound_upper'))) > to_fraction(eps):
                    continue
            except Exception:
                continue
        key = objective_key('auto', cnt['cx'], cnt['depth'], before['cx'], before['depth']) + (cnt['gates'],)
        if best is None or key < best[0]:
            best = (key, name, o, r, cnt)
    if best is not None and cross_check:
        cc = _cross_check(text, best[2], c.n, max(1e-7, 100 * float(to_fraction(eps))))
        rep['cross_check'] = cc
        if cc.get('ok') is False:
            # must never happen; if it does the proved label is not trusted and the input is returned
            rep.update(status='NOT-PROVED', label='input-returned', after=dict(before or {}), route=best[1],
                       why='internal disagreement: the prover accepted a result that fails the numeric cross-check; '
                           'the input is returned. Please report this circuit.', time=round(time.time() - t0, 2))
            return text, rep
    if best is not None:
        _, name, o, r, cnt = best
        st = r['status']
        rep.update(status=st, label=r.get('verification'), route=name + (' [%s]' % r['stage'] if r.get('stage') else ''),
                   after=cnt, bound=_bound_of(r), up_to_global_phase=r.get('up_to_global_phase', True),
                   pipeline_report=_slim(r), time=round(time.time() - t0, 2))
        return o, rep
    rep['after'] = dict(before or {})
    rep['route'] = ' + '.join(t['route'] for t in rep['tried'])
    proved_any = any(t['status'] in ('PROVED', 'PROVED-WITHIN-EPS') for t in rep['tried'])
    if proved_any:
        rep.update(status='UNCHANGED', label='input-returned')
    else:
        rep.update(status='NOT-PROVED', label='input-returned',
                   why=_why_text(first.get('why') if first else None))
    rep['time'] = round(time.time() - t0, 2)
    return text, rep


def _why_text(why):
    why = str(why or 'the prover gave no answer')
    if 'standard reader' in why and 'INPUT' in why:
        return (why + '. Usual cause: the file defines its own gate under a name that the standard library also uses '
                '(for example `gate sxdg a { ... }`), so the meaning of the file is ambiguous; rename that gate.')
    return why


def _slim(r):
    """The pipeline report without bulky fields (kept JSON-serialisable)."""
    keep = ('status', 'verification', 'stage', 'bound_upper', 'eps', 'reader_discrepancy', 'up_to_global_phase',
            'version_in', 'version_out', 'depth_guard', 'candidates', 'time', 'gates_in', 'gates_out')
    out = {k: r[k] for k in keep if k in r}
    if isinstance(r.get('proof'), dict):
        out['proof'] = {k: v for k, v in r['proof'].items() if k in ('verdict', 'method', 'time')}
    return json.loads(json.dumps(out, default=str))


# ------------------------------------------------------------------------------------------------ chip / coupling map
def _parse_coupling(spec):
    """'0-1,1-2' | '[[0,1],[1,2]]' | path of a JSON file | list of pairs | CouplingMap -> sorted list of unordered pairs."""
    pairs = None
    if isinstance(spec, str):
        s = spec.strip()
        if os.path.isfile(s):
            with open(s, encoding='utf-8') as fh:
                s = fh.read().strip()
        try:
            if s.startswith('['):
                pairs = [tuple(int(x) for x in p) for p in json.loads(s)]
            else:
                pairs = [tuple(int(x) for x in p.replace(':', '-').split('-')) for p in s.split(',') if p.strip()]
        except (ValueError, TypeError):
            pairs = None
    else:
        try:
            pairs = [tuple(int(x) for x in p) for p in (spec.get_edges() if hasattr(spec, 'get_edges') else spec)]
        except (ValueError, TypeError):
            pairs = None
    if not pairs or any(len(p) != 2 or p[0] == p[1] or min(p) < 0 for p in pairs):
        raise EasyError('cannot read the coupling map %r' % (spec,),
                        'give pairs of connected qubits: "0-1,1-2,2-3", a JSON list [[0,1],[1,2]] (text or file), or a '
                        'built-in shape: line:N, ring:N, grid:RxC, heavyhex:D, full:N')
    return sorted({(min(p), max(p)) for p in pairs})


def _resolve_device(target, coupling_map):
    """-> (Device, description, objective, is_model_of_a_real_chip)."""
    from .hw.device import Device
    if target is not None and coupling_map is not None:
        raise EasyError('give either a target or a coupling map, not both')
    try:
        if coupling_map is not None:
            if isinstance(coupling_map, str) and ':' in coupling_map and '-' not in coupling_map \
                    and not os.path.isfile(coupling_map) and not coupling_map.strip().startswith('['):
                return Device(coupling_map), 'coupling map %s (native gates cz, rz, sx, x)' % coupling_map, 'twoq', False
            pairs = _parse_coupling(coupling_map)
            from qiskit.providers.fake_provider import GenericBackendV2
            from qiskit.transpiler import CouplingMap
            n = max(max(p) for p in pairs) + 1
            cm = CouplingMap([list(p) for p in pairs] + [[b, a] for a, b in pairs])
            be = GenericBackendV2(n, basis_gates=['cz', 'rz', 'sx', 'x', 'id'], coupling_map=cm, seed=11, noise_info=True)
            return Device(be), 'coupling map with %d qubits, %d couplers (native gates cz, rz, sx, x)' % (n, len(pairs)), \
                'twoq', False
        if isinstance(target, str):
            dev = Device(target)
            if ':' in target:
                return dev, 'synthetic device %s (native gates cz, rz, sx, x)' % target, 'twoq', False
            return dev, ('%s: %d qubits, native two-qubit gate %s (offline model with a stored calibration snapshot; '
                         'IBM Quantum is never contacted)' % (dev.name, dev.n, dev.twoq)), 'fid', True
        dev = Device(target)
        return dev, '%s: %d qubits, native two-qubit gate %s' % (dev.name, dev.n, dev.twoq), 'fid', True
    except EasyError:
        raise
    except ImportError as e:
        raise EasyError('chip models need an optional package: %s' % e, "pip install 'qoptct[hw]'") from None
    except ValueError as e:
        raise EasyError(str(e), 'chip names: ibm_torino, ibm_fez, ibm_sherbrooke, ibm_brisbane, ibm_kingston ... '
                        '(`qoptct optimize --list-targets`); or a shape: line:N, ring:N, grid:RxC, heavyhex:D, full:N') from None


def _refuse_own_matrix(qc, from_file=False):
    """FIX9 (AUD9-H1): EasyError if the circuit has a gate that carries its own matrix (qoptct.rot.qasm.own_matrix_gate, the one
    shared function).  Must be called BEFORE anything replaces gates by their definitions (expand_custom, exact_text)."""
    from .rot.qasm import own_matrix_gate
    bad = own_matrix_gate(qc)
    if not bad:
        return
    how = ('write the gate out with standard gates in the file (for `pow(x) @ gate` or a matrix gate: the gates you mean)'
           if from_file else
           'you can optimize the decomposed circuit instead: qc.decompose() (repeat until no such gate is left); the proof is '
           'then about the decomposed circuit, which may differ from the matrix gate you started with')
    raise EasyError('the circuit has a gate that carries its own matrix (%s); nothing can be proved about it here' % bad,
                    'Qiskit computes with the matrix of such a gate (UnitaryGate, PauliEvolutionGate, `pow(x) @ gate` in '
                    'OpenQASM 3, a class with its own to_matrix), and its definition -- the only thing qoptct could read -- '
                    'may differ from that matrix, so no "proved" label would be honest; ' + how, code=EXIT_NOT_PROVED)


def _strip_final_measurements(qc):
    """-> (unitary circuit without barriers on one flat register, [(qubit, clbit)] final measurements, clbit count).
    EasyError for a measurement that is not final and for reset / classical control."""
    from qiskit import QuantumCircuit
    from .rot.qasm import _special_kind
    out = QuantumCircuit(qc.num_qubits, global_phase=qc.global_phase)
    meas, measured = [], set()
    for ins in qc.data:
        op = ins.operation
        kind = _special_kind(op)
        qs = [qc.find_bit(q).index for q in ins.qubits]
        if kind == 'barrier':
            continue
        if kind == 'measure':
            meas.append((qs[0], qc.find_bit(ins.clbits[0]).index))
            measured.add(qs[0])
            continue
        if kind in ('reset', 'delay') or ins.clbits or getattr(op, 'condition', None) is not None \
                or getattr(op, 'blocks', None):
            from .rot.circuit import Unsupported
            raise _friendly(Unsupported('unsupported instruction: %s' % (kind or op.name)))
        if measured & set(qs):
            from .rot.circuit import Unsupported
            raise _friendly(Unsupported('mid-circuit measurement of qubit %d' % sorted(measured & set(qs))[0]))
        out.append(op, qs)
    return out, meas, qc.num_clbits


def _optimize_hw(qc, target, coupling_map, effort='default', require_proof=False, objective=None, notes=None):
    """Logical QuantumCircuit (class-checked, unitary + final measurements) -> (compiled circuit on physical qubits, Report)."""
    from .hw.compiler import compile_hw
    t0 = time.time()
    _refuse_own_matrix(qc)
    dev, desc, obj, model = _resolve_device(target, coupling_map)
    logical, meas, ncl = _strip_final_measurements(qc)
    if logical.num_qubits > dev.n:
        raise EasyError('the circuit has %d qubits, the target has only %d' % (logical.num_qubits, dev.n),
                        'choose a larger target or coupling map')
    if logical.parameters:
        raise EasyError('the circuit has free parameters (%s); a chip compilation needs numbers'
                        % ', '.join(sorted(p.name for p in logical.parameters)[:5]),
                        'bind them first: qc.assign_parameters({...})')
    obj = objective or obj
    rep = Report(mode='hw', qubits=logical.num_qubits, target=desc, effort=effort, notes=list(notes or []),
                 before=_count_circuit(logical) or {}, fidelity_is_model=model)
    try:
        r = compile_hw(logical, dev, objective=obj, mode='deep' if effort == 'max' else 'fast',
                       use_best=(effort != 'fast'), require_proof=require_proof, allow_unverified=False)
    except ValueError as e:
        raise EasyError('no compiled circuit could be %s: %s' % ('proved' if require_proof else 'verified', e),
                        ('without --require-proof a result that passes the QCEC or the numeric check is returned, clearly '
                         'labelled as "checked, not proved"') if require_proof else
                        'circuits that use more than 24 qubits of the chip cannot be checked by this version',
                        code=EXIT_NOT_PROVED) from None
    lab = r.verification
    m = r.metrics
    rep['after'] = dict(twoq=int(m['twoq']), depth2q=int(m['depth2q']), depth=int(m['depth']), fid=float(m['fid']))
    q = r.best.get('qiskit')
    if q is not None:
        rep['reference'] = dict(twoq=int(q.metrics['twoq']), depth2q=int(q.metrics['depth2q']),
                                depth=int(q.metrics['depth']), fid=float(q.metrics['fid']), verification=q.verification)
    if lab == 'proved-exact':
        st = 'PROVED'
    elif lab == 'proved-within-eps':
        st = 'PROVED-WITHIN-EPS'
        from .hw.formal import ROT_EPS
        rep.update(bound=str(ROT_EPS), eps=str(ROT_EPS))
    elif lab in ('checked-qcec', 'checked-numeric'):
        st = 'CHECKED'
    else:                                   # compile_hw returns only verified candidates; anything else is refused here
        raise EasyError('the compiled circuit could not be verified (label %s)' % lab, code=EXIT_NOT_PROVED)
    rep.update(status=st, label=lab, route='qoptct hw: %s (objective %s)' % (r.strategy, obj),
               init_map=[int(x) for x in r.init_map], final_map=[int(x) for x in r.final_map],
               reproducible=bool(r.reproducible), up_to_global_phase=True)
    out = r.circuit
    if meas:
        from qiskit import ClassicalRegister, QuantumCircuit
        full = QuantumCircuit(out.num_qubits, global_phase=out.global_phase)
        full.add_register(ClassicalRegister(ncl, 'c'))
        full.compose(out, inplace=True)
        for q_, c_ in meas:
            full.measure(r.final_map[q_], c_)
        out = full
        rep['notes'].append('the final measurements were moved to the physical qubits final_map[i]; the proof / check is about '
                            'the circuit before the measurements')
    if model:
        rep['notes'].append('gate counts are exact; "model fidelity" is an estimate from stored calibration data, not a '
                            'measurement on hardware')
    rep['time'] = round(time.time() - t0, 2)
    return out, rep


def _confirmed_circuit(text):
    """OpenQASM text -> Qiskit's reading of it, refused when the file re-defines a standard gate name in a way the standard
    reader does not follow (qoptct.hw.cli.read_qasm_confirmed; the compiled circuit would be another circuit than the file)."""
    from .hw.cli import AmbiguousFile, read_qasm_confirmed
    try:
        return read_qasm_confirmed(text)
    except AmbiguousFile as e:
        raise EasyError(str(e), 'nothing was compiled', code=EXIT_NOT_PROVED) from None
    except Exception as e:
        _parse(text)                        # a friendly message when our reader sees the problem too
        raise EasyError('cannot read the circuit: %s' % (str(e).strip().splitlines() or [type(e).__name__])[0]) from None


# ---------------------------------------------------------------------------------------------------- Python entry
def _rot_pass_route(qc, eps, effort, notes, why):
    """Fallback for circuits that cannot be written as exact text: QoptRotPass on the Qiskit objects (plain optimizer;
    unknown gates, measurements and control flow are walls that are never touched)."""
    from qiskit.transpiler import PassManager
    from .qiskit_qopt import QoptRotPass
    t0 = time.time()
    p = QoptRotPass(fast=(effort == 'fast'), max_eps=eps)
    out = PassManager([p]).run(qc)
    last = p.last or {}
    rep = Report(mode='logical', qubits=qc.num_qubits, eps=str(eps), effort=effort, notes=list(notes),
                 route='QoptRotPass (plain optimizer on the Qiskit objects; %s)' % why,
                 before=_count_circuit(qc) or {}, tried=[])
    lab = last.get('verification')
    if not last.get('replaced') or lab is None:
        rep.update(status='UNCHANGED', label='input-returned', after=dict(rep['before']))
        out = qc
    elif lab == 'proved-exact':
        rep.update(status='PROVED', label=lab, bound='0', after=_count_circuit(out) or {})
    elif lab == 'proved-within-eps':
        rep.update(status='PROVED-WITHIN-EPS', label=lab, bound='%.3g' % last.get('epsilon'), after=_count_circuit(out) or {})
    else:                                   # require_proof is on in QoptRotPass: no other label can replace anything
        rep.update(status='UNCHANGED', label='input-returned', after=dict(rep['before']))
        out = qc
    rep['up_to_global_phase'] = True
    rep['time'] = round(time.time() - t0, 2)
    return out, rep


def _rebuild(qc, out_text):
    """Qiskit's reading of the output text, placed on the registers of the user's circuit."""
    from .rot.blocks import read_text
    o = read_text(out_text)
    res = qc.copy_empty_like()
    res.global_phase = 0
    for ins in o.data:
        res.append(ins.operation, [res.qubits[o.find_bit(q).index] for q in ins.qubits],
                   [res.clbits[o.find_bit(c).index] for c in ins.clbits])
    return res


def optimize(circuit, *, target=None, coupling_map=None, eps='1e-9', effort='default', require_proof=False, budget=None,
             pauli=None, max_gates=MAX_GATES, cross_check=True, objective=None):
    """Optimize a circuit and say honestly how the result was checked.  -> (output, Report).

    circuit: a Qiskit QuantumCircuit (the output is a QuantumCircuit), or OpenQASM 2/3 text or a path of a .qasm file
             (the output is OpenQASM text; with a target: a QuantumCircuit on the physical qubits).
    target / coupling_map: compile for a device -- a chip name ("ibm_torino", an offline model), a backend object, a shape
             ("line:8", "grid:3x4"), or a list of connected pairs.  Without them only the logical circuit is optimized.
    eps: largest accepted proved distance (decimal text, default 1e-9).   effort: "fast" | "default" | "max".
    require_proof: with a target, accept only a rigorous proof (default: also "checked, not proved" results, labelled so).
    Report: str(report) is the human summary; report["status"] is PROVED | PROVED-WITHIN-EPS | UNCHANGED | NOT-PROVED |
    CHECKED; report.proved is True only for the first two.  When nothing proved is better, the input comes back.
    Raises EasyError (a ValueError) with a hint for input that cannot be handled.
    """
    hw = target is not None or coupling_map is not None
    is_qc = hasattr(circuit, 'data') and hasattr(circuit, 'num_qubits')
    name = None
    if is_qc:
        qc = circuit
        if qc.num_qubits == 0:
            raise EasyError('the circuit has no qubits')
        if qc.size() > max_gates:
            raise EasyError('the circuit is too large for the default limits: %d gates (limit %d)' % (qc.size(), max_gates),
                            'raise the limit with max_gates=N; expect minutes to hours')
        _refuse_own_matrix(qc)              # FIX9: before expand_custom / exact_text, for both routes
        if hw:
            from .rot.circuit import Unsupported
            from .rot.qasm import expand_custom
            try:
                flat = expand_custom(qc)
            except Unsupported as e:
                raise _friendly(e) from None
            out, rep = _optimize_hw(flat, target, coupling_map, effort, require_proof, objective)
            rep['input_name'] = qc.name or 'circuit'
            return out, rep
        try:
            text, flat, notes = exact_text(qc)
        except _NoExactText as e:
            out, rep = _rot_pass_route(qc, eps, effort, [], str(e))
            rep['input_name'] = qc.name or 'circuit'
            return out, rep
        out_text, rep = optimize_text(text, eps, effort, budget, pauli, max_gates, cross_check)
        rep['notes'] = notes + [n for n in rep['notes'] if 'barrier' not in n]
        rep['input_name'] = qc.name or 'circuit'
        if out_text is text:
            return qc, rep
        return _rebuild(qc, out_text), rep
    if isinstance(circuit, os.PathLike) or (isinstance(circuit, str) and '\n' not in circuit and ';' not in circuit):
        name = os.fspath(circuit)
        if name.endswith('.qc') and hw:
            try:
                from .hw.benchlib import from_qc
                qc = from_qc(name)
            except FileNotFoundError:
                raise EasyError('input file not found: %s' % name) from None
            except Exception as e:
                raise EasyError('cannot read the .qc file %s: %s' % (name, e)) from None
            out, rep = _optimize_hw(qc, target, coupling_map, effort, require_proof, objective)
            rep['input_name'] = name
            return out, rep
        text = _read_file(name)
    elif isinstance(circuit, str):
        text = circuit
    else:
        raise EasyError('cannot optimize an object of type %s' % type(circuit).__name__,
                        'pass a qiskit.QuantumCircuit, OpenQASM text, or the path of a .qasm file')
    if not _looks_like_qasm(text):
        from .rot.qasm import QasmError
        raise _friendly(QasmError('missing OPENQASM header'), text)
    if hw:
        qc = _confirmed_circuit(text)
        if qc.size() > max_gates:
            raise EasyError('the circuit is too large for the default limits: %d gates (limit %d)' % (qc.size(), max_gates),
                            'raise the limit with --max-gates N')
        _refuse_own_matrix(qc, from_file=True)      # FIX9: before expand_custom
        from .rot.circuit import Unsupported
        from .rot.qasm import expand_custom
        try:
            qc = expand_custom(qc)
        except Unsupported as e:
            raise _friendly(e, text) from None
        out, rep = _optimize_hw(qc, target, coupling_map, effort, require_proof, objective,
                                notes=['user-defined gates of the file were replaced by their definitions']
                                if 'gate ' in text else None)
    else:
        out, rep = optimize_text(text, eps, effort, budget, pauli, max_gates, cross_check)
    if name:
        rep['input_name'] = name
    return out, rep


# ----------------------------------------------------------------------------------------------------- Qiskit pass
def _pass_class():
    from qiskit.converters import circuit_to_dag, dag_to_circuit
    from qiskit.transpiler.basepasses import TransformationPass

    class QoptEasyPass(TransformationPass):
        """`qoptct.optimize` as a Qiskit pass (logical optimization of the whole circuit).

        The circuit is replaced only by a result with a proof (PROVED / PROVED-WITHIN-EPS, bound <= eps); otherwise it is
        returned untouched.  After `run`: `.last` is the Report (str(pass.last) is the summary).  Use it before layout and
        routing (the result uses u, cx and the gates of the input, on any pair of qubits)::

            from qoptct.easy import pass_manager
            out = pass_manager().run(qc)
        """

        def __init__(self, eps='1e-9', effort='default', **options):
            super().__init__()
            self.eps, self.effort, self.options = eps, effort, options
            self.last = None

        def run(self, dag):
            qc = dag_to_circuit(dag)
            try:
                out, rep = optimize(qc, eps=self.eps, effort=self.effort, **self.options)
            except EasyError as e:              # never break a transpilation: leave the circuit alone and say why
                self.last = Report(status='UNCHANGED', label='input-returned', why=e.message, mode='logical',
                                   qubits=qc.num_qubits, notes=[])
                return dag
            self.last = rep
            if out is qc or not rep.proved:
                return dag
            return circuit_to_dag(out)

    return QoptEasyPass


def __getattr__(name):              # QoptEasyPass / QoptEasyInitPlugin need Qiskit: created on first use
    if name == 'QoptEasyPass':
        cls = _pass_class()
        globals()['QoptEasyPass'] = cls
        return cls
    if name == 'QoptEasyInitPlugin':
        cls = _plugin_class()
        globals()['QoptEasyInitPlugin'] = cls
        return cls
    raise AttributeError(name)


def _plugin_class():
    from qiskit.transpiler.preset_passmanagers.plugin import PassManagerStagePlugin

    class QoptEasyInitPlugin(PassManagerStagePlugin):
        """Init-stage plugin ``transpile(qc, backend, init_method="qoptct_easy")``: `QoptEasyPass` on the circuit as the
        user wrote it, then Qiskit's own init stage; layout, routing, translation and optimization follow as usual."""

        def pass_manager(self, pass_manager_config, optimization_level=None):
            from qiskit.transpiler import PassManager
            from .qiskit_qopt import _default_init
            level = 2 if optimization_level is None else optimization_level
            pm = PassManager([__getattr__('QoptEasyPass')()])
            default = _default_init(pass_manager_config, level)
            if default is not None:
                pm.append(default.to_flow_controller())
            return pm

    return QoptEasyInitPlugin


def pass_manager(eps='1e-9', effort='default', **options):
    """A Qiskit PassManager with the one pass QoptEasyPass:  out = qoptct.easy.pass_manager().run(qc)."""
    from qiskit.transpiler import PassManager
    return PassManager([__getattr__('QoptEasyPass')(eps=eps, effort=effort, **options)])


# ---------------------------------------------------------------------------------------------------- command line
_HELP = """\
usage: qoptct optimize INPUT [-o OUTPUT] [--target CHIP | --coupling-map MAP] [options]

Optimize a quantum circuit and say honestly how the result was checked.

  qoptct optimize in.qasm -o out.qasm                        fewer CX gates / less depth, result proved equal to the input
  qoptct optimize in.qasm -o out.qasm --target ibm_torino    compile for a chip model (layout + routing + native gates)
  qoptct optimize in.qasm -o out.qasm --coupling-map 0-1,1-2,2-3

INPUT   OpenQASM 2 or 3 file with any standard gates, final measurements allowed.
        (A Feynman .qc file selects the classic Clifford+T optimizer with its own options, listed at the end.)
OUTPUT  OpenQASM file. Without --target: same OpenQASM version as the input; if nothing proved is better, the input
        is written back byte for byte. With --target: OpenQASM 3 on the physical qubits of the chip; the file is read back
        and must be the verified circuit with every angle bit for bit, else nothing is written (exit code 2).

options:
  -o, --output FILE     where to write the result (without it only the summary is printed)
  --target CHIP         ibm_torino, ibm_fez, ibm_sherbrooke, ... (offline models with a stored calibration snapshot;
                        IBM Quantum is never contacted), or a shape: line:N, ring:N, grid:RxC, heavyhex:D, full:N
  --coupling-map MAP    connected qubit pairs "0-1,1-2", a JSON list [[0,1],[1,2]] (text or file), or a shape as above
  --list-targets        print the known chip names and exit
  --eps E               largest accepted proved error (default 1e-9); a result with a larger bound is never returned
  --effort LEVEL        fast | default | max.  fast: seconds, exact proofs only (`rot optimize`); default: `rot optimize
                        --best`, plus `rot pauli` for small rotation circuits; max: everything, long proof budgets
                        (can take many minutes above 20 qubits)
  --require-proof       with --target: accept only a rigorous proof; otherwise exit code 2 and nothing is written
  --report FILE         write the full report as JSON
  --json                print the report as JSON instead of the summary
  -q, --quiet           print one line only
  --max-gates N         refuse inputs with more gates (default %(max_gates)d)
  --no-cross-check      skip the numeric sanity check of the result (circuits up to %(cross)d qubits; it is not a proof)
  -h, --help            this text

What the status line means:
  PROVED               exact proof: output = input for every input state, up to a global phase
  PROVED WITHIN EPS    rigorous error bound <= eps (operator norm, up to a global phase); the bound is printed
  UNCHANGED            nothing better found; the input itself was written (this does not mean the input is optimal)
  NOT PROVED           nothing could be proved; the input itself was written (exit code 2)
  CHECKED, NOT PROVED  only with --target: the result passed MQT QCEC or a numeric check, which are not proofs

Exit codes: 0 result written (proved, unchanged, or checked-and-labelled); 2 nothing proved / verified;
            3 input or usage error (nothing written).
The expert commands are unchanged: qoptct rot optimize | rot pauli | check | hw ... (see `qoptct --help`).
"""

_VALUE_OPTS_EASY = {'-o', '--output', '--target', '--coupling-map', '--eps', '--effort', '--report', '--max-gates'}
# options of the classic `.qc` optimizer that take a value (needed only to find the positional INPUT in argv)
_VALUE_OPTS_QC = {'-o', '--output', '--report', '--fast-sec', '--mode', '--cx-factor', '--and-variants', '--time-limit',
                  '--and-sec', '--sel-sec', '--tgad-sec', '--contrib-sec', '--source-sec', '--budget'}
_EASY_ONLY = {'--target', '--coupling-map', '--list-targets', '--eps', '--effort', '--json', '-q', '--quiet', '--max-gates',
              '--no-cross-check'}


def find_input(argv):
    """First positional argument of `qoptct optimize ARGS` (None if there is none)."""
    vals = _VALUE_OPTS_EASY | _VALUE_OPTS_QC
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--':
            return argv[i + 1] if i + 1 < len(argv) else None
        if a.startswith('-') and a != '-':
            i += 2 if (a in vals) else 1
            continue
        return a
    return None


def wants_easy(argv):
    """Does `qoptct optimize ARGS` go to this module?  A `.qc` input without --target / --coupling-map goes to the classic
    Clifford+T optimizer exactly as before; OpenQASM input, any easy-only option, and a bare --help come here."""
    inp = find_input(argv)
    opts = {a.split('=')[0] for a in argv if a.startswith('-')}
    if inp is None:
        return bool(opts & (_EASY_ONLY | {'-h', '--help'}))
    if inp.endswith('.qc'):
        return bool(opts & {'--target', '--coupling-map'})
    if inp.lower().endswith(('.qasm', '.qasm2', '.qasm3')) or opts & _EASY_ONLY:
        return True
    try:
        with open(inp, encoding='utf-8') as fh:
            return _looks_like_qasm(fh.read(4096))
    except (OSError, UnicodeDecodeError):
        return False


def _list_targets():
    names = []
    try:
        from qiskit_ibm_runtime import fake_provider as fp
        names = sorted('ibm_' + n[4:-2].lower() if n.endswith('V2') else 'ibm_' + n[4:].lower()
                       for n in dir(fp) if n.startswith('Fake') and 'Provider' not in n and not n.endswith('V1')
                       and n not in ('FakeBackend', 'FakeBackendV2') and 'Fractional' not in n)
    except ImportError:
        print("(chip models need the optional package:  pip install 'qoptct[hw]')")
    print('\n'.join(names + ['line:N', 'ring:N', 'grid:RxC', 'heavyhex:D', 'full:N']))


def main(argv=None):
    """`qoptct optimize` for OpenQASM input.  -> exit code."""
    import argparse
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or '-h' in argv or '--help' in argv:
        print(_HELP % dict(max_gates=MAX_GATES, cross=CROSS_MAX_QUBITS))
        if not argv or find_input(argv) is None:
            print('For a Feynman .qc input (Clifford+T circuits, T and CX count):  qoptct optimize FILE.qc --help')
        return EXIT_OK

    class P(argparse.ArgumentParser):
        def error(self, message):
            print('error: %s\n  hint: qoptct optimize --help' % message, file=sys.stderr)
            raise SystemExit(EXIT_INPUT)

    p = P(prog='qoptct optimize', add_help=False)
    p.add_argument('input', nargs='?')
    p.add_argument('-o', '--output')
    p.add_argument('--target')
    p.add_argument('--coupling-map')
    p.add_argument('--list-targets', action='store_true')
    p.add_argument('--eps', default='1e-9')
    p.add_argument('--effort', default='default')
    p.add_argument('--require-proof', action='store_true')
    p.add_argument('--report')
    p.add_argument('--json', action='store_true')
    p.add_argument('-q', '--quiet', action='store_true')
    p.add_argument('--max-gates', type=int, default=MAX_GATES)
    p.add_argument('--no-cross-check', action='store_true')
    try:
        a = p.parse_args(argv)
    except SystemExit as e:
        return e.code if isinstance(e.code, int) else EXIT_INPUT
    if a.list_targets:
        _list_targets()
        return EXIT_OK
    try:
        if not a.input:
            raise EasyError('no input file given', 'qoptct optimize in.qasm -o out.qasm    (qoptct optimize --help)')
        if a.effort not in EFFORTS:
            raise EasyError('unknown --effort %r' % a.effort, 'use one of: ' + ', '.join(EFFORTS))
        if a.output:
            od = os.path.dirname(os.path.abspath(a.output))
            if not os.path.isdir(od):
                raise EasyError('the output directory does not exist: %s' % od)
            if os.path.isdir(a.output):
                raise EasyError('the output is a directory: %s' % a.output)
            if os.path.exists(a.input) and os.path.exists(a.output) and os.path.samefile(a.input, a.output):
                raise EasyError('the output file is the input file', 'choose another name for -o')
        hw = a.target is not None or a.coupling_map is not None
        out, rep = optimize(a.input, target=a.target, coupling_map=a.coupling_map, eps=a.eps, effort=a.effort,
                            require_proof=a.require_proof, max_gates=a.max_gates, cross_check=not a.no_cross_check)
    except EasyError as e:
        print('error: ' + str(e), file=sys.stderr)
        return e.code
    except MemoryError:
        print('error: out of memory\n  hint: use --effort fast', file=sys.stderr)
        return EXIT_INPUT
    rep['input_name'] = a.input
    if a.output:
        if hw:
            # FIX9 (AUD9-H2): the file must be the verified circuit; Qiskit's exporter rounds angles near fractions of pi
            from .hw.exactfile import ExactFileError, exact_qasm3
            try:
                data, writer = exact_qasm3(out)
            except ExactFileError as e:
                print('error: ' + str(EasyError('the result cannot be written as an OpenQASM 3 file that is exactly the '
                                                'verified circuit: %s' % e, 'nothing was written; from Python, '
                                                'qoptct.optimize(...) returns the circuit object itself')), file=sys.stderr)
                return EXIT_NOT_PROVED
            rep['output_file'] = ('read back by Qiskit: the same instructions as the verified circuit, every angle bit for bit '
                                  '(written by %s)' % writer)
        else:
            data = out
        with open(a.output, 'w', encoding='utf-8') as fh:
            fh.write(data)
        rep['output_name'] = a.output
    code = EXIT_NOT_PROVED if rep.get('status') == 'NOT-PROVED' else EXIT_OK
    rep['exit_code'] = code
    if a.report:
        with open(a.report, 'w', encoding='utf-8') as fh:
            json.dump(rep, fh, indent=1, default=str)
    if a.json:
        print(json.dumps(rep, indent=1, default=str))
    elif a.quiet:
        b, af = rep.get('before') or {}, rep.get('after') or {}
        print('%s: CX %s -> %s, depth %s -> %s' % (STATUS_TEXT.get(rep['status'], (rep['status'],))[0], b.get('cx'),
                                                   af.get('cx', af.get('twoq')), b.get('depth'), af.get('depth')))
    else:
        print(rep.summary())
        if not a.output:
            print('  (no -o given: nothing was written)')
    return code


if __name__ == '__main__':
    sys.exit(main())
