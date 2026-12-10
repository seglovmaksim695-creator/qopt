"""qoptct -- a verified Clifford+T circuit optimizer (T count and CX count). Project name: qopt.

The distribution and the import package are called ``qoptct`` (the name ``qopt`` on PyPI belongs to an
unrelated project):  ``pip install qoptct``  /  ``import qoptct``.

Easy entry (any gates, OpenQASM 2/3 or Qiskit circuits; module qoptct.easy):
Command line:  qoptct optimize in.qasm -o out.qasm [--target ibm_torino | --coupling-map 0-1,1-2]
Python:        from qoptct import optimize; out, report = optimize(qc); print(report)

Clifford+T circuits as Feynman .qc files (the classic optimizer, unchanged):
Command line:  qoptct optimize INPUT.qc [-o OUT] [--mode cx|balanced|t] [--clean] [--meas] [--net] [--post] ...
Python:        import qoptct; names, ref, best, how = qoptct.optimize("circuit.qc")
Qiskit:        from qoptct.qiskit_qopt import QoptPass
               transpile(qc, optimization_method="qoptct")   # transpiler stage plugin

PyTorch is optional and only needed for the neural mode (``--net``):  pip install "qoptct[net]".

Internal modules use flat imports (``import evo_lib``) and ``import qoptct`` for the core functions; the package
directory is therefore put on sys.path when qoptct is imported, and the public names of ``qoptct.qopt_core``
(load_qc, save_qc, prove, optimize, ... and the time limits PROG_SEC, PROVE_SEC, FOLD_SEC, PYZX_SEC) are
re-exported here. Caches go to $QOPT_CACHE (default ~/.cache/qopt).
"""
import os as _os
import sys as _sys

__version__ = "0.10.0"
_PKG = _os.path.dirname(_os.path.abspath(__file__))
if _PKG not in _sys.path:
    _sys.path.insert(0, _PKG)

from . import qopt_core as _core  # noqa: E402

globals().update({k: v for k, v in vars(_core).items() if not k.startswith("__") and k not in ("_os", "_sys")})


_optimize_qc = _core.optimize          # the classic .qc optimizer (also reachable as qoptct.qopt_core.optimize)


def optimize(circuit, *args, **kwargs):
    """One entry point.

    * A Qiskit ``QuantumCircuit``, OpenQASM 2/3 text, or the path of an OpenQASM file -> :func:`qoptct.easy.optimize`:
      ``out, report = optimize(qc)``; ``optimize(qc, target="ibm_torino")`` compiles for a chip model.
    * The path of a Feynman ``.qc`` file (or any call with the classic positional / keyword arguments) -> the classic
      Clifford+T optimizer, exactly as before: ``names, ref, best, how = optimize("circuit.qc")``.
    """
    import os
    is_path = isinstance(circuit, (str, os.PathLike))
    if is_path:
        s = os.fspath(circuit)
        easy_in = ("\n" in s or ";" in s or s.lower().endswith((".qasm", ".qasm2", ".qasm3"))
                   or "target" in kwargs or "coupling_map" in kwargs)
        if not easy_in and not s.endswith(".qc") and not args and os.path.isfile(s):
            try:
                from .easy import _looks_like_qasm
                with open(s, encoding="utf-8") as fh:
                    easy_in = _looks_like_qasm(fh.read(4096))
            except (OSError, UnicodeDecodeError):
                easy_in = False
        if not easy_in or args:
            return _optimize_qc(circuit, *args, **kwargs)
    from .easy import optimize as _easy
    return _easy(circuit, *args, **kwargs)
