# SPDX-License-Identifier: Apache-2.0
"""S7: speed-ups of the Pauli resynthesis must not change results.  Memoised functions return what the plain functions
return, the early stop of the Clifford synthesis never changes the chosen circuit, a window synthesised on its own wires
gives the whole-register result, and a wrong answer in a memo is never PROVED (canaries)."""
import itertools
import random

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.quantum_info import Clifford, random_clifford

from qoptct.rot import paulisynth as ps
from qoptct.rot.cli import frame_prover, pauli_text
from qoptct.rot.depth import count_text
from qoptct.rot.angle import Ang
from qoptct.rot.pauliframe import Frame, _canon as slow_canon, frame_of, herm, sign_of
from qoptct.rot.qasm import loads
from test_rot_pauli import TWO_LOCAL, rand_qasm

METHODS = ('greedy', 'ag', 'layers')


def _prims(text):
    return loads(text, terminal_measure='keep').prims()


def _gl(qc):
    return [(i.operation.name, tuple(qc.find_bit(q).index for q in i.qubits)) for i in qc.data]


def _cliffords():
    out = [random_clifford(n, seed=100 * n + s) for n in (1, 2, 3, 4, 5, 6) for s in range(6)]
    for s in range(12):                    # products of small Cliffords on a larger register (what windows give)
        rng = random.Random(s)
        qc = QuantumCircuit(7)
        for _ in range(rng.randint(0, 3)):
            k = rng.randint(1, 3)
            qc.compose(random_clifford(k, seed=rng.randint(0, 10 ** 6)).to_circuit(), rng.sample(range(7), k), inplace=True)
        out.append(Clifford(qc))
    return out


def _all_methods(cl):
    """The synthesis loop as it was before S7 (no early stop): -> (chosen circuit, CX of every method)."""
    from qiskit.synthesis import synth_clifford_ag, synth_clifford_greedy, synth_clifford_layers
    fn = dict(greedy=synth_clifford_greedy, ag=synth_clifford_ag, layers=synth_clifford_layers)
    best, cs = None, []
    for m in METHODS:
        qc = ps._clifford_pm().run(fn[m](cl))
        c = qc.count_ops().get('cx', 0)
        cs.append(c)
        if best is None or c < best[0]:
            best = (c, qc)
    return best[1], cs


def test_cx_lower_bound_holds_and_early_stop_keeps_the_choice():
    hit = 0
    for cl in _cliffords():
        ref, cs = _all_methods(cl)
        lb = ps._cx_lower(cl)
        assert lb <= min(cs)                                   # a lower bound for every synthesis
        got = ps._clifford_circuit_raw(cl)
        assert _gl(got) == _gl(ref)                            # the early stop changes nothing
        assert Clifford(got) == cl
        hit += cs[0] <= lb
    assert hit >= 5                                            # the shortcut is really exercised


def test_cx_lower_bound_examples():
    qc = QuantumCircuit(6)
    assert ps._cx_lower(Clifford(qc)) == 0
    qc.h(0), qc.s(3), qc.x(5)
    assert ps._cx_lower(Clifford(qc)) == 0                     # one-qubit gates need no CX
    qc.cx(0, 3), qc.cz(4, 5), qc.cx(5, 2)
    assert ps._cx_lower(Clifford(qc)) == 3                     # classes {0, 3} and {2, 4, 5}
    qc2 = QuantumCircuit(3)
    qc2.cx(0, 1), qc2.cx(0, 1)
    assert ps._cx_lower(Clifford(qc2)) == 0                    # the bound is about the operator, not the circuit


def test_clifford_memo_returns_the_plain_result():
    ps._CLIFF.clear()
    for cl in _cliffords()[:20]:
        a = ps._clifford_circuit(cl)
        b = ps._clifford_circuit(Clifford(cl.tableau.copy()))
        assert a is b and _gl(a) == _gl(ps._clifford_circuit_raw(cl))
    x = QuantumCircuit(2)
    x.x(0)
    z = QuantumCircuit(2)
    z.z(0)
    # same bits, other signs: different entries
    assert _gl(ps._clifford_circuit(Clifford(x))) != _gl(ps._clifford_circuit(Clifford(z)))


def _slow_table(F):
    n = F.n
    tab = np.zeros((2 * n, 2 * n + 1), dtype=bool)
    for r, P in enumerate(list(F.X) + list(F.Z)):
        for q in range(n):
            tab[r, q] = bool((P[0] >> q) & 1)
            tab[r, n + q] = bool((P[1] >> q) & 1)
        tab[r, 2 * n] = sign_of(P) < 0
    return tab


def test_frame_tableau_equals_bit_by_bit_table():
    cases = [_prims(rand_qasm(5, 50, seed)) for seed in range(8)]
    cases.append((70, [('h', 0), ('cx', 0, 69), ('cx', 69, 33), ('x', 64), ('h', 63), ('cx', 63, 64), ('swap', 7, 8)]))   # > 64 wires
    for n, prims in cases:
        F, _ = frame_of(n, prims)
        tab = _slow_table(F)
        assert np.array_equal(ps._frame_tableau_dag(F).tableau, tab)
        assert ps.frame_tableau(F) == Clifford(tab, validate=True).adjoint()


def test_embed_is_the_clifford_on_those_wires():
    for seed in range(20):
        rng = random.Random(seed)
        n = rng.randint(2, 7)
        m = rng.randint(1, n - 1)
        ws = sorted(rng.sample(range(n), m))
        cl = random_clifford(m, seed=seed)
        qc = QuantumCircuit(n)
        qc.compose(cl.to_circuit(), ws, inplace=True)
        e = ps._embed(cl, ws, n)
        assert e == Clifford(qc)
        Clifford(e.tableau.copy(), validate=True)


def _local_windows():
    for seed in range(10):
        rng = random.Random(seed)
        n, prims = _prims(rand_qasm(3, 14 + seed, 500 + seed, sym=bool(seed % 3 == 0)))
        big = rng.choice((5, 6, 9))
        ws = sorted(rng.sample(range(big), n))
        yield big, ps._relabel(prims, ws)


def test_window_on_its_own_wires_equals_whole_register():
    for n, prims in _local_windows():
        for fo, oc, split in itertools.product((False, True), (True, False), (True, False)):
            res = []
            for local in (False, True):
                ps.clear_cache()
                ps.LOCAL = local
                try:
                    res.append(ps.resynth(n, prims, optimize_count=oc, split=split, free_order=fo))
                except ps.SynthFailed as e:
                    res.append(str(e))
                finally:
                    ps.LOCAL = True
            assert res[0] == res[1]


def test_resynth_memo_plain_result_fresh_copy_and_no_mix_up():
    n, prims = _prims(rand_qasm(4, 30, 7))
    ps.clear_cache()
    a = ps.resynth(n, prims)
    assert a == ps._resynth(n, prims)
    a.append('junk')                                   # the caller may change its copy
    b = ps.resynth(n, prims)
    assert 'junk' not in b and b == ps._resynth(n, prims)
    # a window that differs in one wire / one angle is another entry
    i = next(i for i, p in enumerate(prims) if p[0] == 'ph' and not p[2].is_clifford())
    other = list(prims)
    other[i] = ('ph', other[i][1], other[i][2].scale(3))
    c = ps.resynth(n, other)
    assert c == ps._resynth(n, other) and c != b
    assert frame_prover(n, c, other)['verdict'] == 'PROVED' and frame_prover(n, c, prims)['verdict'] != 'PROVED'
    # the same window on other wires is found by renumbering, and is that window's own result
    for sh in ([1, 2, 4, 6], [0, 3, 5, 7]):
        moved = ps._relabel(prims, sh)
        d = ps.resynth(8, moved)
        assert frame_prover(8, d, moved)['verdict'] == 'PROVED'
        ps.LOCAL = False
        try:
            assert d == ps._resynth(8, moved)
        finally:
            ps.LOCAL = True


def test_failures_are_memoised_as_failures():
    ps.clear_cache()
    prims = [('h', 0), ('cx', 0, 1)]                   # no rotation: free_order has nothing to reorder, still a result
    r1 = ps.resynth(3, prims)
    assert r1 == ps.resynth(3, prims)
    n, p = _prims(rand_qasm(4, 40, 21))
    for _ in range(2):                                 # the second call takes the stored failure
        try:
            ps.resynth(n, p, free_order=True)
            failed = False
        except ps.SynthFailed:
            failed = True
        try:
            ps._resynth(n, p, free_order=True)
            ref_failed = False
        except ps.SynthFailed:
            ref_failed = True
        assert failed == ref_failed


def test_best_resynth_post_memo_is_per_function():
    n, prims = _prims(rand_qasm(4, 30, 9))
    ps.clear_cache()

    def post_a(n_, p):
        return list(p)

    def post_b(n_, p):
        return list(p) + [('h', 0), ('h', 0)]
    a, _ = ps.best_resynth(n, prims, post=post_a)
    b, _ = ps.best_resynth(n, prims, post=post_b)
    a2, _ = ps.best_resynth(n, prims, post=post_a)
    assert a == a2 and b == a + [('h', 0), ('h', 0)]
    ps.clear_cache()
    assert ps.best_resynth(n, prims, post=post_a)[0] == a


def test_count_text_memo():
    t1 = rand_qasm(4, 30, 1)
    t2 = rand_qasm(4, 30, 2)
    a = count_text(t1)
    assert count_text(t1) == a and count_text(t2) == count_text(t2)
    from qiskit import qasm3, transpile
    q = transpile(qasm3.loads(t2), basis_gates=['cx', 'u'], optimization_level=0)
    assert count_text(t2) == (q.count_ops().get('cx', 0), q.depth())


@pytest.mark.parametrize('which', ['_resynth', '_core', '_clifford_circuit_raw'])
def test_canary_wrong_synthesis_is_never_proved(monkeypatch, which):
    """A wrong answer from a (memoised) synthesis step must never become a PROVED output that differs from the input."""
    from test_rot_pauli import op_of, same_up_to_phase
    real = getattr(ps, which)
    calls = [0]

    def broken(*a, **k):
        r = real(*a, **k)
        calls[0] += 1
        if which == '_resynth':
            return r + [('h', 0)]
        if which == '_core':
            return r[0] + [('x', 0)], r[1]
        qc = r.copy()
        qc.h(0)
        return qc
    ps.clear_cache()
    ps._CLIFF.clear()
    monkeypatch.setattr(ps, which, broken)
    out, rep = pauli_text(TWO_LOCAL)
    ps.clear_cache()
    ps._CLIFF.clear()
    assert calls[0] > 0
    assert out is not None and rep['status'] == 'PROVED'
    assert same_up_to_phase(op_of(TWO_LOCAL), op_of(out))


def test_pauli_text_same_with_and_without_local(monkeypatch):
    for seed in range(3):
        text = rand_qasm(5, 40, 900 + seed)
        ps._CLIFF.clear()
        a, ra = pauli_text(text)
        monkeypatch.setattr(ps, 'LOCAL', False)
        ps._CLIFF.clear()
        b, rb = pauli_text(text)
        monkeypatch.setattr(ps, 'LOCAL', True)
        assert a == b and ra['status'] == rb['status'] and ra.get('stage') == rb.get('stage')


def _rand_rots(rng, n, m, pool):
    rots = []
    for _ in range(m):
        x, z = rng.randrange(1 << n), rng.randrange(1 << n)
        if not (x | z):
            x = 1
        rots.append((herm(x, z), rng.choice(pool)(rng)))
    return rots


_F = __import__('fractions').Fraction
_POOLS = [
    # many Clifford angles: extractions, removals, sign changes, merges to zero
    [lambda r: Ang.pi(_F(r.randrange(-8, 9), 4)), lambda r: Ang.pi(_F(r.randrange(-16, 17), 8)), lambda r: Ang()],
    # numeric angles as a QASM file gives them, plus exact ones
    [lambda r: Ang({'rad': _F(r.uniform(-7, 7))}), lambda r: Ang.pi(_F(r.randrange(-8, 9), 4)),
     lambda r: Ang({'rad': _F(r.choice([0.25, -0.25, 1.5])), 'pi': _F(r.randrange(-4, 5), 4)})],
    # symbols
    [lambda r: Ang({r.choice('ab'): _F(r.choice([1, -1, 2]))}), lambda r: Ang({'a': 1, 'pi': _F(r.randrange(-8, 9), 4)}),
     lambda r: Ang.pi(_F(r.randrange(-8, 9), 4)), lambda r: Ang({'a': _F(-1)})],
]


@pytest.mark.parametrize('seed', range(60))
def test_incremental_canon_equals_pauliframe_canon(seed):
    """Same list, same frame, same 'gave up' as the reference normal form, on lists built to merge, cancel and cascade."""
    rng = random.Random(seed)
    for rep in range(25):
        n = rng.choice((1, 2, 2, 3, 3, 4, 6))
        m = rng.choice((0, 1, 2, 5, 12, 30, 60))
        rots = _rand_rots(rng, n, m, _POOLS[(seed + rep) % 3])
        mr = rng.choice((10000, 10000, 1, 2, 3, 5, 8, 13, 21, 40))
        F1, F2 = Frame(n), Frame(n)
        a, _ = slow_canon(F1, list(rots), mr)
        b, _ = ps._canon(F2, list(rots), mr)
        assert a == b, (seed, rep, n, m, mr)
        if a is not None:
            assert F1.key() == F2.key()


def test_incremental_canon_on_circuits_and_non_positive_input():
    for seed in range(20):
        n, prims = _prims(rand_qasm(5, 80, 40 + seed, sym=bool(seed % 2)))
        F1, r1 = frame_of(n, prims)
        F2, r2 = frame_of(n, prims)
        a, _ = slow_canon(F1, r1)
        b, _ = ps._canon(F2, r2)
        assert a == b and F1.key() == F2.key()
    # a Pauli that is not in the positive form goes to the reference code (same answer by construction)
    rots = [((1, 1, 3), Ang.pi(_F(1, 8))), (herm(1, 0), Ang.pi(_F(1, 4))), ((1, 1, 3), Ang.pi(_F(1, 8)))]
    F1, F2 = Frame(1), Frame(1)
    assert slow_canon(F1, list(rots))[0] == ps._canon(F2, list(rots))[0] and F1.key() == F2.key()


def test_cx_pass_on_block_wires_equals_whole_register():
    from qoptct.rot import opt
    for seed in range(12):
        rng = random.Random(seed)
        n, prims = _prims(rand_qasm(4, 60, 700 + seed, sym=bool(seed % 2)))
        big = rng.choice((6, 9, 13))
        ws = sorted(rng.sample(range(big), n))
        moved = ps._relabel(prims, ws)
        # two separate blocks on other wires as well
        extra = [('cx', a, b) for a, b in [(0, big - 1), (big - 1, 0), (0, big - 1)] if a != b]
        for circ in (moved, moved + [('h', ws[0])] + moved, extra + moved):
            res = []
            for local in (False, True):
                opt.LOCAL = local
                try:
                    res.append((opt.cx_pass(big, circ), opt.optimize_prims(big, circ)))
                finally:
                    opt.LOCAL = True
            assert res[0] == res[1]


def test_qasm3_parse_memo_gives_independent_equal_circuits():
    from qiskit import qasm3
    from qoptct.stdgate import loads3, qiskit_read
    from qoptct.rot.blocks import read_text
    t = rand_qasm(4, 30, 5)
    a = loads3(t)
    a.h(0)                                      # a caller may change its copy
    a.data[0] = a.data[1]
    b, c, d = loads3(t), read_text(t), qiskit_read(t)[0]
    ref = qasm3.loads(t)
    assert b == ref and c == ref and d == ref and a != ref
    with pytest.raises(Exception):
        loads3('OPENQASM 3.0; qubit[1] q; nonsense q[0];')
    with pytest.raises(Exception):              # a failure is not stored as a result
        loads3('OPENQASM 3.0; qubit[1] q; nonsense q[0];')


def test_rounds_budget_is_work_not_seconds(monkeypatch):
    """A slow clock must not change the result; a small work budget stops the rounds."""
    import time as _time
    n, prims = _prims(TWO_LOCAL)
    ps.clear_cache()
    a = ps.pauli_optimize_rounds(n, prims, rounds=3, budget=120.0, ks=(4, None))
    t = [0.0]

    def slow_clock():
        t[0] += 1000.0
        return t[0]
    monkeypatch.setattr(_time, 'time', slow_clock)
    ps.clear_cache()
    b = ps.pauli_optimize_rounds(n, prims, rounds=3, budget=120.0, ks=(4, None))
    monkeypatch.undo()
    assert a == b
    ps.clear_cache()
    calls = []
    real = ps.pauli_optimize
    monkeypatch.setattr(ps, 'pauli_optimize', lambda *x, **k: (calls.append(1), real(*x, **k))[1])
    ps.pauli_optimize_rounds(n, prims, rounds=3, budget=0.0, ks=(4, None))
    assert len(calls) == 1
