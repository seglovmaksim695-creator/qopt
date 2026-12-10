"""U2: the easy entry point -- `qoptct optimize in.qasm -o out.qasm [--target ...]` and `from qoptct import optimize`.

What is tested: the output equals the input (Qiskit Operator), the labels are honest (a spoofed gate name is never
"proved" into another circuit, a bound never exceeds eps), the messages for bad input, and that the old commands and
the old Python call still work.
"""
import json
import math
import pathlib
import subprocess
import sys

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.circuit import Gate, Parameter
from qiskit.quantum_info import Operator

import qoptct
from qoptct import easy
from qoptct.easy import EasyError, Report, optimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = 'OPENQASM 2.0;\ninclude "qelib1.inc";\n'
DEMO = H2 + ('qreg q[3];\ncreg c[3];\nh q[0];\nrz(pi/8) q[0];\ncx q[0],q[1];\nrz(pi/8) q[0];\nrzz(0.3) q[1],q[2];\n'
             'cx q[1],q[2];\ncx q[1],q[2];\nrx(0.2) q[2];\nrx(-0.2) q[2];\nswap q[0],q[2];\ncx q[0],q[2];\nmeasure q -> c;\n')
SPOOF = H2 + 'gate sxdg a { h a; }\nqreg q[2];\nsxdg q[0];\nt q[0];\nh q[0];\ncx q[0],q[1];\ncx q[0],q[1];\n'
PROOFS = ('PROVED', 'PROVED-WITHIN-EPS')


def run(*args):
    code = 'import sys; from qoptct.qopt_core import main; sys.argv[0] = "qoptct"; main()'
    return subprocess.run([sys.executable, '-c', code, *map(str, args)], capture_output=True, text=True, cwd=str(ROOT),
                          timeout=600)


def unitary(qc):
    return Operator(qc.remove_final_measurements(inplace=False))


def demo_circuits():
    out = []
    a = QuantumCircuit(3, name='rot')
    a.h(0); a.rz(math.pi / 8, 0); a.cx(0, 1); a.rz(math.pi / 8, 0); a.rzz(0.3, 1, 2); a.cx(1, 2); a.cx(1, 2)
    a.rx(0.2, 2); a.rx(-0.2, 2); a.swap(0, 2); a.cx(0, 2)
    out.append(a)
    b = QuantumCircuit(4, name='qaoa')
    for q in range(4):
        b.h(q)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 0), (0, 2)):
        b.cx(i, j); b.rz(0.731, j); b.cx(i, j)
    for q in range(4):
        b.rx(0.412, q)
    out.append(b)
    c = QuantumCircuit(3, name='toffoli')
    c.ccx(0, 1, 2); c.t(0); c.ccx(0, 1, 2); c.cz(1, 2); c.cz(1, 2); c.u(0.1, 0.2, 0.3, 1)
    out.append(c)
    d = QuantumCircuit(2, name='bell')
    d.h(0); d.cx(0, 1)
    out.append(d)
    rng = np.random.default_rng(7)
    e = QuantumCircuit(4, name='random')
    for _ in range(40):
        i, j = (int(x) for x in rng.choice(4, 2, replace=False))
        k = int(rng.integers(5))
        if k == 0:
            e.cx(i, j)
        elif k == 1:
            e.rz(float(rng.normal()), i)
        elif k == 2:
            e.h(i)
        elif k == 3:
            e.cp(float(rng.normal()), i, j)
        else:
            e.t(j)
    out.append(e)
    return out


# ------------------------------------------------------------------------------------------------- Python API
@pytest.mark.parametrize('qc', demo_circuits(), ids=lambda q: q.name)
def test_api_output_equals_input(qc):
    out, rep = optimize(qc)
    assert isinstance(rep, Report) and rep['status'] in PROOFS + ('UNCHANGED',), rep
    assert unitary(out).equiv(unitary(qc))                    # independent check by Qiskit
    b, a = rep['before'], rep['after']
    assert a['cx'] <= b['cx'] and (a['cx'] < b['cx'] or a['depth'] <= b['depth'])
    if rep['status'] == 'UNCHANGED':
        assert out is qc and not rep.proved
    else:
        assert rep.proved and rep['label'] in ('proved-exact', 'proved-within-eps')
    if rep['status'] == 'PROVED-WITHIN-EPS':
        assert float(rep['bound']) <= 1e-9
    json.dumps(rep, default=str)
    s = str(rep)
    assert 'CX gates' in s and 'status' in s and 'depth' in s


def test_api_improves_and_keeps_registers_and_measurements():
    qc = QuantumCircuit(3, 3)
    qc.h(0); qc.rz(math.pi / 8, 0); qc.cx(0, 1); qc.rz(math.pi / 8, 0); qc.cx(1, 2); qc.cx(1, 2)
    qc.measure([0, 1, 2], [2, 1, 0])
    out, rep = optimize(qc)
    assert rep.proved and rep['after']['cx'] == 1 and rep['before']['cx'] == 3
    assert out.qregs == qc.qregs and out.cregs == qc.cregs
    meas = sorted((out.find_bit(i.qubits[0]).index, out.find_bit(i.clbits[0]).index) for i in out.data
                  if i.operation.name == 'measure')
    assert meas == [(0, 2), (1, 1), (2, 0)]
    assert unitary(out).equiv(unitary(qc))


def test_tiny_eps_never_gives_a_within_eps_label_above_it():
    qc = demo_circuits()[1]
    out, rep = optimize(qc, eps='1e-30')
    assert rep['status'] in ('PROVED', 'UNCHANGED'), rep       # a float circuit cannot be certified to 1e-30
    assert unitary(out).equiv(unitary(qc))


def test_user_gate_with_a_standard_name_is_read_by_its_definition():
    g = Gate('t', 1, [])
    d = QuantumCircuit(1); d.h(0)
    g.definition = d                                          # a "t" that is really H
    qc = QuantumCircuit(2)
    qc.append(g, [0]); qc.t(0); qc.append(g, [0]); qc.cx(0, 1); qc.cx(0, 1)
    out, rep = optimize(qc)
    assert unitary(out).equiv(Operator(qc))                   # the meaning of the user's circuit: H T H
    wrong = QuantumCircuit(2); wrong.t(0); wrong.t(0); wrong.t(0)
    assert not unitary(out).equiv(Operator(wrong))


def test_gate_without_definition_is_a_clear_error():
    qc = QuantumCircuit(1); qc.append(Gate('mystery', 1, []), [0])
    with pytest.raises(EasyError) as e:
        optimize(qc)
    assert 'neither a standard gate' in str(e.value) and 'hint' in str(e.value)


def test_free_parameters_use_the_rotation_pass():
    a = Parameter('a')
    qc = QuantumCircuit(2); qc.rz(a, 0); qc.rz(a, 0); qc.cx(0, 1); qc.cx(0, 1); qc.h(1)
    out, rep = optimize(qc)
    assert 'QoptRotPass' in rep['route'] and rep['status'] in PROOFS + ('UNCHANGED',)
    for v in (0.3, -1.7):
        assert Operator(out.assign_parameters({p: v for p in out.parameters})).equiv(Operator(qc.assign_parameters({a: v})))
    assert rep['after']['cx'] == 0


def test_gate_without_qelib_name_uses_the_rotation_pass():
    qc = QuantumCircuit(2); qc.iswap(0, 1); qc.h(0); qc.h(0); qc.rz(0.2, 1); qc.rz(0.3, 1)
    out, rep = optimize(qc)
    assert 'QoptRotPass' in rep['route']
    assert Operator(out).equiv(Operator(qc))


def test_exact_text_is_read_back_bit_for_bit():
    qc = QuantumCircuit(3)
    for x in (math.pi / 4, math.pi / 4 + 9e-13, 1e-300, 5e-324, -0.0, 3.0, -15.707963267948964, 1.7976931348623157e308,
              0.1 + 0.2, 2 ** 60 + 0.0):
        qc.rz(x, 0); qc.u(x, -x, x / 3, 1); qc.cp(x, 0, 2); qc.rzz(x, 1, 2)
    text, flat, notes = easy.exact_text(qc)
    from qoptct.stdgate import qiskit_read
    assert easy._same_instructions(qc, qiskit_read(text)[0]) is None
    # Qiskit's own exporter does not have this property (it prints pi/4 + 9e-13 as pi/4): that is why it is not used
    from qiskit import qasm2
    small = QuantumCircuit(1); small.rz(math.pi / 4 + 9e-13, 0)
    assert easy._same_instructions(small, qiskit_read(qasm2.dumps(small))[0]) is not None
    assert easy._same_instructions(small, qiskit_read(easy.exact_text(small)[0])[0]) is None
    bad = QuantumCircuit(1); bad.rz(float('nan'), 0)
    with pytest.raises(easy._NoExactText):
        easy.exact_text(bad)


def test_text_api_and_spoofed_gate_name():
    out, rep = optimize(DEMO)
    assert rep.proved and isinstance(out, str) and out != DEMO
    from qoptct.rot.blocks import read_text
    assert unitary(read_text(out)).equiv(unitary(read_text(DEMO)))
    out, rep = optimize(SPOOF)                                # the file gives `sxdg` another meaning: nothing may be proved
    assert out is SPOOF and rep['status'] == 'NOT-PROVED' and not rep.proved and 'rename' in rep['why']
    with pytest.raises(EasyError):                            # ... and nothing is compiled for a chip either
        optimize(SPOOF, coupling_map='line:2')


def test_pass_manager_one_liner():
    qc = demo_circuits()[0]
    pm = easy.pass_manager()
    out = pm.run(qc)
    assert Operator(out).equiv(Operator(qc))
    assert out.count_ops().get('cx', 0) + 3 * out.count_ops().get('swap', 0) < 6
    p = easy.QoptEasyPass()
    from qiskit.transpiler import PassManager
    bell = demo_circuits()[3]
    assert PassManager([p]).run(bell) == bell and p.last['status'] == 'UNCHANGED'
    plug = easy.QoptEasyInitPlugin()
    from qiskit.transpiler import PassManagerConfig
    assert Operator(plug.pass_manager(PassManagerConfig(), 1).run(qc)).equiv(Operator(qc))


def test_old_python_call_still_returns_the_classic_tuple():
    names, ref, best, how = qoptct.optimize(str(ROOT / 'bench_qc' / 'tof_3.qc'), fast=True, use_cache=False)
    assert len(names) == 5 and how is not None
    assert qoptct.qopt_core.optimize is qoptct._optimize_qc


# ---------------------------------------------------------------------------------------------- chip / coupling map
def test_coupling_map_result_is_checked_and_labelled():
    qc = QuantumCircuit(3, 3)
    qc.h(0); qc.cx(0, 2); qc.rz(0.3, 2); qc.cx(0, 2); qc.cx(1, 2); qc.measure([0, 1, 2], [0, 1, 2])
    out, rep = optimize(qc, coupling_map='0-1,1-2')
    assert rep['mode'] == 'hw' and rep['status'] in PROOFS + ('CHECKED',)
    assert rep['label'] in ('proved-exact', 'proved-within-eps', 'checked-qcec', 'checked-numeric')
    assert (rep['status'] == 'CHECKED') == rep['label'].startswith('checked-')
    for i in out.data:                                        # only coupled pairs are used
        qs = sorted(out.find_bit(q).index for q in i.qubits)
        assert len(qs) == 1 or tuple(qs) in ((0, 1), (1, 2))
    from qoptct.hw.check import verify_compiled
    logical = qc.remove_final_measurements(inplace=False)
    comp = out.remove_final_measurements(inplace=False)
    assert verify_compiled(logical, comp, rep['init_map'], rep['final_map']) is True
    meas = sorted((out.find_bit(i.qubits[0]).index, out.find_bit(i.clbits[0]).index) for i in out.data
                  if i.operation.name == 'measure')
    assert meas == sorted((rep['final_map'][q], q) for q in range(3))
    s = str(rep)
    assert 'two-qubit gates' in s and 'init_map' in s
    if rep['status'] == 'CHECKED':
        assert 'NOT PROVED' in s


@pytest.mark.slow
def test_target_chip_model(tmp_path):
    pytest.importorskip('qiskit_ibm_runtime')
    src, dst = tmp_path / 'in.qasm', tmp_path / 'out.qasm'
    src.write_text(DEMO)
    r = run('optimize', src, '-o', dst, '--target', 'ibm_torino', '--report', tmp_path / 'r.json')
    assert r.returncode == 0, r.stderr
    rep = json.loads((tmp_path / 'r.json').read_text())
    assert rep['mode'] == 'hw' and rep['status'] in PROOFS + ('CHECKED',) and 'offline model' in r.stdout
    assert ('NOT PROVED' in r.stdout) == (rep['status'] == 'CHECKED')
    from qiskit import qasm3
    out = qasm3.loads(dst.read_text())
    assert out.num_qubits == 133 and set(out.count_ops()) <= {'cz', 'rz', 'sx', 'x', 'measure'}
    from qoptct.hw.check import verify_compiled
    from qoptct.rot.blocks import read_text
    assert verify_compiled(read_text(DEMO).remove_final_measurements(inplace=False),
                           out.remove_final_measurements(inplace=False), rep['init_map'], rep['final_map']) is True


def test_target_errors():
    qc = QuantumCircuit(4); qc.cx(0, 3)
    with pytest.raises(EasyError) as e:
        optimize(qc, coupling_map='line:3')
    assert '4 qubits' in str(e.value)
    with pytest.raises(EasyError) as e:
        optimize(qc, target='ibm_no_such_chip')
    assert e.value.code == 3
    with pytest.raises(EasyError):
        optimize(qc, coupling_map='nonsense')
    with pytest.raises(EasyError):
        optimize(qc, target='line:4', coupling_map='0-1')
    assert easy._parse_coupling('[[0,1],[2,1]]') == [(0, 1), (1, 2)]


def test_hw_proof_does_not_trust_the_qasm2_exporter():
    """HOLES U2-H1: 40 angles pi/4 + 9e-13 against pi/4 are 1.8e-11 apart; Qiskit's exporter printed both as pi/4 and the
    hardware prover answered proved (within 1e-11).  With the exact writer there is no such proof."""
    from qoptct.hw.formal import rot_proof
    lo, co = QuantumCircuit(2), QuantumCircuit(2)
    lo.h(0); co.h(0)
    for _ in range(40):
        lo.rz(math.pi / 4 + 9e-13, 0); lo.h(1); lo.h(1)
        co.rz(math.pi / 4, 0); co.h(1); co.h(1)
    lo.cx(0, 1); co.cx(0, 1)
    assert rot_proof(lo, co, [0, 1], [0, 1], eps='1e-11') is None
    assert rot_proof(lo, lo.copy(), [0, 1], [0, 1], eps='1e-11') in ('proved-exact', 'proved-within-eps')


def test_hw_refuses_a_file_that_redefines_a_standard_gate_name(tmp_path):
    """HOLES U2-H2: `qoptct hw` read `gate sxdg a { h a; }` ... `sxdg q[0];` as the library sxdg and labelled the result."""
    from qoptct.hw.cli import AmbiguousFile, load_circuit, read_qasm_confirmed, redefined_standard_names
    p = tmp_path / 'spoof.qasm'
    p.write_text(SPOOF)
    assert redefined_standard_names(SPOOF) == ['sxdg']
    with pytest.raises(AmbiguousFile):
        load_circuit(str(p))
    r = run('hw', '--backend', 'line:2', p, '-o', tmp_path / 'o.qasm')
    assert r.returncode == 3 and 'ambiguous' in r.stderr and not (tmp_path / 'o.qasm').exists()
    # a file that re-defines a standard name with the SAME meaning is still accepted (old Qiskit exports do that) ...
    same = H2 + 'gate rzz(theta) a,b { cx a,b; u1(theta) b; cx a,b; }\nqreg q[2];\nh q[0];\nrzz(0.3) q[0],q[1];\n'
    assert redefined_standard_names(same) == ['rzz'] and read_qasm_confirmed(same).num_qubits == 2
    # ... and so are files with their own gates under other names, and plain files
    own = H2 + 'gate mygate a,b { cx a,b; t b; }\nqreg q[2];\nmygate q[0],q[1];\n'
    assert redefined_standard_names(own) == [] and read_qasm_confirmed(own).num_qubits == 2
    p.write_text(DEMO)
    assert load_circuit(str(p)).num_qubits == 3


# --------------------------------------------------------------------------------------------------- command line
def test_cli_optimize_qasm(tmp_path):
    src, dst, rj = tmp_path / 'in.qasm', tmp_path / 'out.qasm', tmp_path / 'r.json'
    src.write_text(DEMO)
    r = run('optimize', src, '-o', dst, '--report', rj)
    assert r.returncode == 0, r.stderr
    assert 'CX gates     : 9 -> ' in r.stdout and 'PROVED' in r.stdout and 'error bound' in r.stdout
    rep = json.loads(rj.read_text())
    assert rep['status'] in PROOFS and rep['after']['cx'] < 9 and rep['exit_code'] == 0
    c = run('check', src, dst, '--eps', '1e-9')               # the old, independent command agrees
    assert c.returncode == 0, c.stdout + c.stderr
    q = run('optimize', src, '-q', '--effort', 'fast')
    assert q.returncode == 0 and len(q.stdout.strip().splitlines()) == 1


def test_cli_nothing_to_gain_writes_the_input_back(tmp_path):
    src, dst = tmp_path / 'bell.qasm', tmp_path / 'o.qasm'
    text = H2 + 'qreg q[2];\nh q[0];\ncx q[0],q[1];\n'
    src.write_text(text)
    r = run('optimize', src, '-o', dst)
    assert r.returncode == 0 and 'UNCHANGED' in r.stdout and dst.read_text() == text
    src.write_text(SPOOF)
    r = run('optimize', src, '-o', dst)
    assert r.returncode == 2 and 'NOT PROVED' in r.stdout and dst.read_text() == SPOOF


def test_cli_error_messages(tmp_path):
    def err(text, *more, name='x.qasm'):
        p = tmp_path / name
        if text is not None:
            p.write_text(text)
        r = run('optimize', p, '-o', tmp_path / 'o.qasm', *more)
        assert r.returncode == 3, (r.returncode, r.stdout, r.stderr)
        assert r.stderr.startswith('error: ') and 'Traceback' not in r.stderr
        assert not (tmp_path / 'o.qasm').exists()
        return r.stderr
    assert 'not found' in err(None, name='missing.qasm')
    assert 'empty' in err('')
    assert 'not an OpenQASM file' in err('hello world')
    assert 'opaque' in err(H2 + 'opaque bar a;\nqreg q[1];\nbar q[0];\n')
    assert 'neither a standard gate' in err(H2 + 'qreg q[1];\nfrobnicate q[0];\n')
    assert 'final measurements only' in err(H2 + 'qreg q[2];\ncreg c[2];\nh q[0];\nmeasure q[0]->c[0];\ncx q[0],q[1];\n')
    assert 'too large' in err(DEMO, '--max-gates', '3')
    assert 'unknown backend' in err(DEMO, '--target', 'ibm_no_such_chip')
    assert 'coupling map' in err(DEMO, '--coupling-map', 'abc')
    assert '--effort' in err(DEMO, '--effort', 'turbo')
    assert 'eps' in err(DEMO, '--eps', 'zero')
    (tmp_path / 'x.qasm').write_text(DEMO)
    r = run('optimize', tmp_path / 'x.qasm', '-o', tmp_path / 'x.qasm')
    assert r.returncode == 3 and 'input file' in r.stderr


def test_cli_help_and_routing():
    r = run('optimize', '--help')
    assert r.returncode == 0
    for word in ('--target', '--coupling-map', 'PROVED WITHIN EPS', 'UNCHANGED', 'Exit codes', '.qc'):
        assert word in r.stdout, word
    assert '--target' in run('--help').stdout or 'in.qasm' in run('--help').stdout
    w = easy.wants_easy
    assert w(['a.qasm', '-o', 'b.qasm']) and w(['-o', 'b.qasm', 'a.qasm']) and w(['--target', 'ibm_torino', 'a.qasm'])
    assert w(['a.qc', '--target', 'line:5']) and w(['--help']) and w(['--list-targets'])
    assert not w(['a.qc']) and not w(['a.qc', '-o', 'out.qasm']) and not w(['a.qc', '--fast', '--report', 'r.qasm'])
    assert not w(['a.qc', '--help']) and not w([]) and not w(['--mode', 't', 'a.qc', '-o', 'x.qasm'])


def test_cli_old_qc_command_is_unchanged(tmp_path):
    out = tmp_path / 'tof_3_opt.qc'
    r = run('optimize', ROOT / 'bench_qc' / 'tof_3.qc', '-o', out, '--fast', '--require-proof', '--report', tmp_path / 'r.json')
    assert r.returncode == 0, r.stderr
    rep = json.loads((tmp_path / 'r.json').read_text())
    assert rep['verification'] == 'proved-exact'
    assert run('prove', out, ROOT / 'bench_qc' / 'tof_3.qc').returncode == 0
    h = run('optimize', ROOT / 'bench_qc' / 'tof_3.qc', '--help')
    assert '--mode' in h.stdout and '--tgad' in h.stdout      # the classic help
    assert run('optimize').returncode == 3                    # no input: usage error as before
    src = tmp_path / 'in.qasm'
    src.write_text(DEMO)
    assert run('rot', 'optimize', src, '-o', tmp_path / 'a.qasm').returncode == 0
    assert run('rot', 'pauli', src, '-o', tmp_path / 'b.qasm', '--fast').returncode == 0
