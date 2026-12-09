"""Independent quality measure for a compiled circuit: noisy density-matrix simulation (needs ``qiskit-aer``).

``metrics.analyze`` computes a first-order estimate (product of gate / readout fidelities and a T1/T2 idle term) -- the very
quantity the qoptct compiler optimizes.  This module checks a compiled circuit by *simulating* it instead:

* the circuit (physical qubits of the device model) is scheduled as-soon-as-possible with the calibrated gate durations;
* every native gate gets the calibrated depolarizing + thermal-relaxation error (Aer ``NoiseModel.from_backend``), every idle
  period is simulated as exact T1/T2 relaxation (Aer ``RelaxationNoisePass`` on the inserted delays);
* the state is carried exactly (density matrix, no shot noise); read-out errors are applied exactly to the distribution
  as a symmetric flip with the calibrated read-out error of every measured qubit.

Reported per input state: ``state_fid`` = <psi_ideal| rho |psi_ideal> (rho on the logical qubits, read where the logical
qubits end), the Hellinger fidelity and the total-variation distance of the measured distribution against the ideal
distribution.  Inputs: one computational-basis state (``basis``) and random product states (``n_random``).

Limits: only the used physical qubits are simulated (``<= max_qubits``, default 12; above it ``None`` is returned).  The noise
comes from the SAME calibration data as ``analyze`` (a different *method*, not different data); to test against another
calibration pass ``noise_dev`` (another snapshot of the same coupling map).
"""
import math

import numpy as np
from qiskit import QuantumCircuit
from ..rot.qasm import _special_kind as _kind

MAX_QUBITS = 12


def _aer():
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, RelaxationNoisePass
    return AerSimulator, NoiseModel, RelaxationNoisePass


def _noise_model(dev):
    _, NoiseModel, _ = _aer()
    key = id(dev)
    cache = _noise_model.__dict__.setdefault("cache", {})
    if key not in cache:
        cache[key] = (NoiseModel.from_backend(dev.backend, gate_error=True, readout_error=False,
                                              thermal_relaxation=True, temperature=0), dev)
    return cache[key][0]


def used_qubits(circ):
    s = set()
    for ins in circ.data:
        if _kind(ins.operation) in ("barrier", "delay"):
            continue
        s.update(circ.find_bit(q).index for q in ins.qubits)
    return s


def _scheduled(circ, dev):
    """circ with ASAP-scheduled delays on the device model (durations in seconds -> dt = 1 ns)."""
    from qiskit.transpiler import PassManager, InstructionDurations
    from qiskit.transpiler.passes import ASAPScheduleAnalysis, PadDelay
    from qiskit.circuit import Delay
    _, _, RelaxationNoisePass = _aer()
    used = sorted(used_qubits(circ))
    durs = []
    for q in used:
        durs += [("sx", [q], int(round(dev.dur1[q] * 1e9))), ("x", [q], int(round(dev.dur1[q] * 1e9))),
                 ("rz", [q], 0), ("id", [q], int(round(dev.dur1[q] * 1e9)))]
    for (a, b), d in dev.dur2.items():
        if a in used and b in used:
            for pair in ((a, b), (b, a)):
                durs.append((dev.twoq, list(pair), int(round(d * 1e9))))
    idur = InstructionDurations(durs, dt=1e-9)
    work = QuantumCircuit(circ.num_qubits, global_phase=circ.global_phase)
    for ins in circ.data:
        if _kind(ins.operation) in ("barrier", "delay"):
            continue
        work.append(ins.operation, [circ.find_bit(q).index for q in ins.qubits])
    work.unit = "dt"
    pm = PassManager([ASAPScheduleAnalysis(idur), PadDelay(durations=idur)])
    sched = pm.run(work)
    t1 = [min(dev.t1[q], 1e3) * 1.0 if math.isfinite(dev.t1[q]) else 1e3 for q in range(circ.num_qubits)]
    t2 = [min(dev.t2[q], 2 * t1[q]) if math.isfinite(dev.t2[q]) else 2 * t1[q] for q in range(circ.num_qubits)]
    relax = RelaxationNoisePass(t1s=[x * 1e9 for x in t1], t2s=[x * 1e9 for x in t2], dt=1.0, op_types=Delay)
    return relax(sched)


def _readout(p, ro_errs):
    """symmetric flip of every bit of the distribution vector p (bit i = qubit i, little endian)."""
    n = len(ro_errs)
    t = p.reshape((2,) * n)  # axis j <-> bit n-1-j
    for i, e in enumerate(ro_errs):
        ax = n - 1 - i
        t = (1 - e) * t + e * np.flip(t, axis=ax)
    return t.reshape(-1)


def _prep_gate(u):
    from qiskit.circuit.library import UnitaryGate
    return UnitaryGate(u, label="prep")


def _rand_u(rng):
    z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))


def simulate(logical, comp, dev, init_map, final_map, *, noise_dev=None, n_random=2, max_qubits=MAX_QUBITS,
             seed=7, basis_bits=None):
    """-> dict (state_fid_basis, state_fid_rand (list), state_fid_mean, hellinger, tvd, used_qubits, seconds) or None when the circuit
    uses more than ``max_qubits`` physical qubits.  ``logical``: circuit on n qubits (no measurements)."""
    import time
    from qiskit.quantum_info import Statevector
    AerSimulator, _, _ = _aer()
    t0 = time.time()
    n = logical.num_qubits
    used = used_qubits(comp) | set(init_map) | set(final_map)
    if len(used) > max_qubits:
        return None
    nd = noise_dev or dev
    sched = _scheduled(comp, nd)
    sim = AerSimulator(method="density_matrix", noise_model=_noise_model(nd), max_parallel_threads=1,
                       max_memory_mb=2500)
    rng = np.random.default_rng(seed)
    if basis_bits is None:
        basis_bits = [int(b) for b in rng.integers(0, 2, size=n)]
    xs = np.array([[0, 1], [1, 0]], dtype=complex)
    eye = np.eye(2, dtype=complex)
    inputs = [("basis", [xs if b else eye for b in basis_bits])] + \
             [("rand%d" % i, [_rand_u(rng) for _ in range(n)]) for i in range(n_random)]
    ro = [nd.ro_err[q] for q in final_map]
    out = {"state_fid_rand": []}
    for kind, us in inputs:
        # ideal output of the logical circuit
        pre = QuantumCircuit(n)
        for i, u in enumerate(us):
            pre.unitary(u, [i])
        pre.compose(logical, inplace=True)
        psi = Statevector.from_label("0" * n).evolve(pre)
        # compiled circuit with the (noise-free) preparation on the initial positions
        c = QuantumCircuit(comp.num_qubits)
        for i, u in enumerate(us):
            c.append(_prep_gate(u), [init_map[i]])
        c.compose(sched, inplace=True)
        c.save_density_matrix(list(final_map), label="rho")
        res = sim.run(c, shots=1).result()
        rho = np.asarray(res.data(0)["rho"])
        f = float(np.real(np.vdot(psi.data, rho @ psi.data)))
        if kind == "basis":
            out["state_fid_basis"] = f
            pn = _readout(np.real(np.diag(rho)).clip(0), ro)
            pn = pn / pn.sum()
            pi_ = psi.probabilities()
            out["hellinger"] = float(np.sum(np.sqrt(pn * pi_)) ** 2)
            out["tvd"] = float(0.5 * np.abs(pn - pi_).sum())
        else:
            out["state_fid_rand"].append(f)
    allf = [out["state_fid_basis"]] + out["state_fid_rand"]
    out["state_fid_mean"] = float(np.mean(allf))
    out["used_qubits"] = len(used)
    out["seconds"] = round(time.time() - t0, 2)
    return out
