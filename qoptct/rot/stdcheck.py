# SPDX-License-Identifier: Apache-2.0
"""Independent reading of an OpenQASM text by a STANDARD reader for `qoptct rot fold` (FIX1, after audit AUD1 K1).

Since FIX2 this is a thin wrapper of the one shared gate qoptct.stdgate (used by every command that reads OpenQASM text
and may answer PROVED): angle scan (numbers or intermediate values > 2^20, functions, division by pi -> refused),
reading by Qiskit, comparison primitive by primitive with an ABSOLUTE angle tolerance modulo 2*pi (the difference is
computed exactly), matrices at most MAX_DENSE qubits.  Anything else is "not confirmed" and `rot fold` then does not
answer PROVED.
"""
from ..stdgate import (ANGLE_TOL as TOL, MAX_DENSE, angle_close, check, flatten, from_rot, qiskit_read,  # noqa: F401
                       _unitary_part)


def check_text(text, ours, tol=TOL):
    """Read `text` with Qiskit and compare with `ours` (our reading of the same text, a qoptct.rot.qasm.Circ).
    -> dict(agree, phase_agree, method, reader, why).  agree=False also when the comparison is impossible."""
    return check(text, lambda: from_rot(ours), tol)
