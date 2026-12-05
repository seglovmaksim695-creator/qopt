# SPDX-License-Identifier: Apache-2.0
"""qoptct.rot (prototype, branch r1-rot): circuits with arbitrary / symbolic Rz angles.

    angle.py    exact angles: linear forms over pi, exact radians, parameters, opaque expressions
    circuit.py  primitive form (h, x, cx, swap, phase on a parity, global phase), Qiskit import/export
    sympath.py  symbolic-angle path sum on top of qoptct.dyadic.core; prove_equal_sym
    fold.py     phase folding (rotation merging) with exact angles
    miter.py    interleaved miter (input-side gates, several schedules / rule orders) for changed H skeletons
    interp.py   dyadic instance interpolation: exact for all values of up to 3 parameters (degree-bound lemma)
    sympath.prove(n, out, ref, phase='global'|'exact'): aligned -> interleaved miter -> R1 miter -> interpolation
"""
