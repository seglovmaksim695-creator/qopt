"""Before / after table of the README for `qoptct optimize` (the easy command), on the shipped example circuits.

Run:  python scripts/easy_examples.py [--no-chip]      (writes results/measurements/U2/examples.json and examples.md)

Logical rows: `qoptct.optimize(file)`; every changed output is checked once more by the independent command
`qoptct check IN OUT --eps 1e-9` and by Qiskit's Operator.  Chip rows: `qoptct.optimize(file, target="ibm_torino")`
(offline model FakeTorino of qiskit-ibm-runtime; needs `pip install "qoptct[hw]"`), checked once more numerically with
the layout (qoptct.hw.check.verify_compiled).  Times depend on the machine and its load.
"""
import json
import pathlib
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qiskit.quantum_info import Operator  # noqa: E402

import qoptct  # noqa: E402
from qoptct.check.cli import main as check_main  # noqa: E402
from qoptct.rot.blocks import read_text  # noqa: E402

CIRC = ROOT / 'docs' / 'examples' / 'circuits'
OUT = ROOT / 'results' / 'measurements' / 'U2'
LOGICAL = ['qft_8', 'qaoa_10', 'vqe_real_amp_10', 'ghz_8']
CHIP = [('qaoa_10', 'ibm_torino'), ('qft_8', 'ibm_torino')]


def main():
    rows = []
    tmp = pathlib.Path(tempfile.mkdtemp(prefix='qoptct_u2_'))
    for name in LOGICAL:
        src = CIRC / (name + '.qasm')
        t0 = time.time()
        out, rep = qoptct.optimize(str(src))
        dt = time.time() - t0
        text = src.read_text()
        dst = tmp / (name + '_out.qasm')
        dst.write_text(out)
        chk = None
        if out != text:
            chk = check_main([str(src), str(dst), '--eps', '1e-9'])          # 0 = PROVED / PROVED-WITHIN-EPS
        a = Operator(read_text(text).remove_final_measurements(inplace=False))
        b = Operator(read_text(out).remove_final_measurements(inplace=False))
        rows.append(dict(kind='logical', circuit=name, qubits=rep['qubits'], before=rep['before'], after=rep['after'],
                         status=rep['status'], label=rep['label'], bound=rep.get('bound'), route=rep['route'],
                         independent_check_exit=chk, operator_equal=bool(a.equiv(b)), seconds=round(dt, 1)))
        print(rows[-1], flush=True)
    if '--no-chip' not in sys.argv:
        from qoptct.hw.check import verify_compiled
        for name, target in CHIP:
            src = CIRC / (name + '.qasm')
            t0 = time.time()
            out, rep = qoptct.optimize(str(src), target=target)
            dt = time.time() - t0
            logical = read_text(src.read_text()).remove_final_measurements(inplace=False)
            num = verify_compiled(logical, out.remove_final_measurements(inplace=False), rep['init_map'], rep['final_map'])
            rows.append(dict(kind='chip', circuit=name, target=target, qubits=rep['qubits'], before=rep['before'],
                             after=rep['after'], reference_qiskit_o3=rep.get('reference'), status=rep['status'],
                             label=rep['label'], route=rep['route'], numeric_check=num, seconds=round(dt, 1)))
            print(rows[-1], flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'examples.json').write_text(json.dumps(dict(version=qoptct.__version__, rows=rows), indent=1))
    L = ['# `qoptct optimize` on the example circuits (scripts/easy_examples.py)', '',
         'CX and depth: both circuits rewritten to {cx, u} (a swap = 3 CX). Times are from a busy machine.', '',
         '| circuit | qubits | CX before | CX after | depth before | depth after | status | proved bound | `qoptct check` | time, s |',
         '|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        if r['kind'] == 'logical':
            L.append('| %s | %d | %d | %d | %d | %d | %s | %s | %s | %s |' % (
                r['circuit'], r['qubits'], r['before']['cx'], r['after']['cx'], r['before']['depth'], r['after']['depth'],
                r['status'], r['bound'] if r['bound'] is not None else '-',
                {None: '- (input returned)', 0: 'proved'}.get(r['independent_check_exit'], 'exit %s' % r['independent_check_exit']),
                r['seconds']))
    chip = [r for r in rows if r['kind'] == 'chip']
    if chip:
        L += ['', '| circuit | target | 2q gates: qoptct | 2q gates: Qiskit level 3 | 2q depth: qoptct | 2q depth: Qiskit level 3 | status (label) | time, s |',
              '|---|---|---|---|---|---|---|---|']
        for r in chip:
            q = r.get('reference_qiskit_o3') or {}
            L.append('| %s | %s | %d | %s | %d | %s | %s (%s) | %s |' % (
                r['circuit'], r['target'], r['after']['twoq'], q.get('twoq', '-'), r['after']['depth2q'], q.get('depth2q', '-'),
                r['status'], r['label'], r['seconds']))
    (OUT / 'examples.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
