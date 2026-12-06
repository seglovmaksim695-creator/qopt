# SPDX-License-Identifier: Apache-2.0
"""`qoptct check IN OUT [--eps E] [--perm P]`: is the output OUT of a foreign compiler equal to its input IN?

Answers (see qoptct.check.core): PROVED, PROVED-WITHIN-EPS, REFUTED (with a counterexample), UNKNOWN.
Exit codes: 0 PROVED or PROVED-WITHIN-EPS, 1 REFUTED, 2 UNKNOWN, 3 usage / input error.
"""
import argparse
import json
import sys

from .core import EXIT, PermError, check_texts

EXIT_INPUT = 3


def _read(path):
    try:
        with open(path, encoding='utf-8') as fh:
            return fh.read()
    except (OSError, UnicodeDecodeError) as e:
        print('error: cannot read %s: %s' % (path, e), file=sys.stderr)
        return None


def summary(rep):
    s = rep['status']
    if s == 'PROVED':
        m = (rep.get('proof') or {}).get('method')
        return 'PROVED (exact, up to a global phase) by %s' % m
    if s == 'PROVED-WITHIN-EPS':
        b = rep.get('bound', {})
        return 'PROVED-WITHIN-EPS %s: rigorous bound %s (operator norm, up to a global phase), twin proved by %s' % (
            rep['eps_text'], b.get('total_upper'), (rep.get('proof') or {}).get('method'))
    if s == 'REFUTED':
        c = rep['counterexample']
        st = c.get('state') or c.get('kind')
        return 'REFUTED: input %s (%s) gives output distance %.4g (> eps)' % (c['kind'], st, c['distance'])
    return 'UNKNOWN: %s' % rep.get('why')


def main(argv):
    p = argparse.ArgumentParser(prog='qoptct check', description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('input', help='IN: the circuit given to the compiler (OpenQASM 2 or 3)')
    p.add_argument('output', help='OUT: the circuit the compiler returned (OpenQASM 2 or 3)')
    p.add_argument('--eps', default='1e-12', help='allowed distance, decimal text, exact (default 1e-12); '
                   'PROVED-WITHIN-EPS only with a rigorous bound <= eps')
    p.add_argument('--perm', help='output qubit permutation, e.g. 2,0,1: qubit i of IN is on wire perm[i] of OUT '
                   '(never guessed; e.g. Qiskit final_layout, TKET implicit permutation)')
    p.add_argument('--budget', type=float, default=30.0, help='seconds for the proof stages (default 30)')
    p.add_argument('--no-refute', action='store_true', help='do not search for a counterexample')
    p.add_argument('--report', help='write the JSON report here')
    p.add_argument('--json', action='store_true', help='print the JSON report instead of the one-line answer')
    try:
        a = p.parse_args(argv)
    except SystemExit as e:
        return EXIT_INPUT if e.code else 0
    ref, out = _read(a.input), _read(a.output)
    if ref is None or out is None:
        return EXIT_INPUT
    try:
        rep = check_texts(ref, out, a.eps, a.budget, a.perm, refute=not a.no_refute)
    except (PermError, ValueError) as e:
        print('error: %s' % e, file=sys.stderr)
        return EXIT_INPUT
    rep.update(input=a.input, output=a.output)
    if a.report:
        with open(a.report, 'w', encoding='utf-8') as fh:
            json.dump(rep, fh, indent=1, default=str)
    if a.json:
        print(json.dumps(rep, indent=1, default=str))
    else:
        print(summary(rep))
        print('  stages: ' + ', '.join('%s=%s (%.2fs)' % (s['stage'], s['verdict'], s['time']) for s in rep['stages']))
        if rep.get('permutation'):
            print('  output permutation (explicit): %s' % rep['permutation']['perm'])
    return EXIT[rep['status']]


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
