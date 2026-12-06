"""qoptct.fast -- the `--fast` mode of the unitary optimizer (new in 0.9-dev).

Same checking as the default unitary mode: every returned circuit is checked against the input and labelled
(`proved-exact` / `proved-zx`: a proof; `checked-numeric`: only a numerical check, NOT a proof; `input-returned`).
Without --require-proof a result that passed only the numerical check can be returned (label `checked-numeric`);
with --require-proof only a proved result is returned, otherwise the input itself.  All labels mean equality up to
a global phase.  What is different is only the search:

* only the cheap portfolio programs with the best gain per second (order and caps chosen from the profile in
  work/S1: mcx_resynth, vphase_push, combo2_permpair, rtof3_esop, ...), run in that order while the time budget lasts;
* every program has a cap (its own limit and what is left of the budget); the programs that are far too slow are
  never started;
* the proof is tried with the exact path-sum prover of qoptct.verify FIRST (a proof for every input state, usually
  0.1-2 s), and only then with the older checks (Operator for <= 10 qubits, PyZX, a numerical check on two random
  states if the time left allows it).  A candidate that the exact prover REFUTES is dropped, whatever the other
  checks say;
* no CX post-pass (it costs 20 % of the default run for 0.7 % of the CX); `--deep` / the default mode keep it;
* a small cache of proven results (key: hash of the lowered input circuit); a cached result is proven AGAIN
  before it is returned, so the cache never weakens the guarantee.
"""
import hashlib, json, os, time
from pathlib import Path
from qoptct.qsource import QasmText

FAST_SEC = float(os.environ.get("QOPT_FAST_SEC", "8"))
# (program module, share of the search budget it may still use when it starts)
FAST_ORDER = ("c0015_mcx_resynth", "c0002_vphase_push", "c0006_combo2_permpair", "c0017_rtof3_esop",
              "c0011_rtof3_vphase", "c0014_majcarry_ppresynth", "c0009_phasepoly_rtof4", "c0013_unify_permpair_vphase",
              "c0005_phasepoly_graysynth", "c0001_combo2")
# run time of a program ~ c * G**a * n**b  (G = gates after lowering, n = qubits); fitted by work/S1/scripts/fit_times.py on the 23
# bench_qc circuits and three generated adders (n = 34..130); median error 30-80 %, so it is only used to SKIP programs that
# would not fit (predicted > 0.8 x the time left), never to promise a time
TIME_MODEL = {
    "c0001_combo2": (1.195e-07, 2.04, 1.09), "c0002_vphase_push": (1.623e-07, 1.97, 0.74),
    "c0005_phasepoly_graysynth": (2.743e-05, 1.06, 1.68), "c0006_combo2_permpair": (7.033e-06, 2.35, -1.30),
    "c0009_phasepoly_rtof4": (4.253e-03, 0.52, 1.18), "c0011_rtof3_vphase": (6.174e-06, 1.36, 1.24),
    "c0013_unify_permpair_vphase": (1.266e-05, 1.30, 1.20), "c0014_majcarry_ppresynth": (2.731e-05, 1.95, -0.28),
    "c0017_rtof3_esop": (8.581e-06, 1.32, 1.31),
}
SKIP_FACTOR = 0.8
EXACT_FIRST_MAX_QUBITS = 30   # above this PyZX is tried first (cheaper, but it can answer only "equal" or "no idea")
PROOF_EXTRA = float(os.environ.get("QOPT_FAST_PROOF_EXTRA", "12"))  # seconds the proof of the best candidate may take beyond the budget
MAX_PROVER_MB = int(os.environ.get("QOPT_FAST_MAX_MB", "1500"))  # the exact prover is stopped above this resident size


def predict_sec(name, gates, n):
    m = TIME_MODEL.get(name)
    return 0.0 if m is None else m[0] * gates ** m[1] * n ** m[2]


SEARCH_SHARE = 0.85       # of the budget for the programs, the rest is for the proofs (0.1-0.3 s with ref_path up to 30 qubits)
PATIENCE = int(os.environ.get("QOPT_FAST_PATIENCE", "0"))  # early stop after this many programs in a row with no gain; 0 = off (measured: on = -50% time on small circuits but +3.7% CX)
MIN_START = 0.25          # do not start a program with less than this many seconds left
CACHE_VERSION = 2
# work-budget mode (default): the budget is counted in model seconds (TIME_MODEL), not by the clock, so the same input
# gives the same output whatever the load of the machine.  The wall-clock caps below are only emergency caps; if one fires
# the report says reproducible: false.
WORK_CAP_FACTOR = float(os.environ.get("QOPT_FAST_CAP_FACTOR", "6"))  # emergency wall cap = this x search budget
PROOF_WORK_SEC = float(os.environ.get("QOPT_FAST_PROOF_SEC", "40"))   # proof time per candidate in work mode
FOLD_RATE = 8e-5          # model seconds per gate of the first folding pass (5.5 s on 66k gates, measured in work/S1)
MIN_CHARGE = 0.1          # model seconds charged at least per program run


def _cache_dir():
    d = Path(os.environ.get("QOPT_CACHE", str(Path.home() / ".cache" / "qopt"))) / "fast"
    return d


def _key(ref, n, clock=False):
    return hashlib.sha256(json.dumps([n, ref, "clock" if clock else "work"]).encode()).hexdigest()


def _exact_status(qc, c, names, ref, seconds, ref_path=None):
    """Status string of the exact path-sum prover (qoptct.verify) on candidate c against ref, or None if it is
    not installed / gave no answer.  'PROVED' | 'REFUTED' | 'UNKNOWN' | ..."""
    if not qc.contrib_available("verify") or seconds < 0.5:
        return None
    import tempfile, shutil
    tmp = Path(tempfile.mkdtemp(prefix="qopt_ref_"))
    try:
        path = str(Path(ref_path).resolve()) if ref_path else str(tmp / "ref.qc")
        if not ref_path:
            qc.save_qc(path, names, ref)
        r, why = qc.call_contrib("verify", "prove", (QasmText(qc.low_to_qasm(len(names), c)), path, False, float(seconds)),
                                 seconds=float(seconds), grace=1.0, max_rss_mb=MAX_PROVER_MB)
        return r.get("status") if isinstance(r, dict) else (None if why is None else "UNKNOWN: " + str(why)[:60])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def prove_fast(qc, c, ref, names, deadline, ref_path=None):
    """-> (True | False | None, label).  True with label 'proved-exact' | 'proved-zx' (proofs) or 'checked-numeric'
    (a numerical check: NOT a proof; qc.REQUIRE_PROOF makes the caller reject it).  False = refuted (label 'refuted');
    None = no answer in the time."""
    n = len(names)
    left = lambda: deadline - time.time()
    import sys
    sys.path.insert(0, str(qc.ROOT)); sys.path.insert(0, str(qc.ROOT / "proto2"))

    def pyzx(cap):
        try:
            import bench_real as br
            sec = min(left(), cap)
            return sec > 0.2 and bool(qc.limited(sec, lambda: br.ours_to_zx(c, n).verify_equality(br.ours_to_zx(ref, n))))
        except (Exception, qc._TO):
            return False

    if n > EXACT_FIRST_MAX_QUBITS and pyzx(4.0):  # measured: the exact prover needs ~10 s at 66 qubits, PyZX 3 s (when it succeeds)
        return True, "proved-zx"
    st = _exact_status(qc, c, names, ref, max(1.0, left()), ref_path)
    if st == "PROVED":
        return True, "proved-exact"
    if st == "REFUTED":
        return False, "refuted"
    if n <= 10:  # full unitary compared with a floating tolerance (milliseconds); a check, not a proof
        try:
            eq = bool(qc.prove_how(c, ref, n, names, ref_path, 0.0)[0])  # seconds=0: no second call of the exact prover
        except Exception:  # pragma: no cover
            return None, "Operator error"
        return (True, "checked-numeric") if eq else (False, "refuted")
    # older checks of the default mode, only as far as the time allows
    if n <= EXACT_FIRST_MAX_QUBITS and pyzx(5.0):
        return True, "proved-zx"
    if n <= 26 and 9e-9 * (len(c) + len(ref)) * 2 ** n < left():
        from verify import numeric_equal
        try:
            return (True, "checked-numeric") if qc.limited(max(0.2, left()), numeric_equal, c, ref, n) \
                else (False, "refuted")
        except qc._TO:
            pass
    return None, "no proof in the time budget"


def fast_unitary(qc, names, hl, budget=None, use_cache=True, info=None, ref_path=None, clock=False):
    """-> (ref, best, how).  `how` is None if nothing better than the input was proven (best is then ref)."""
    import sys
    sys.path.insert(0, str(qc.EV))
    import evo_lib, bench_hook
    info = {} if info is None else info
    budget = FAST_SEC if budget is None else float(budget)
    t0 = time.time(); deadline = t0 + budget
    n = len(names)
    ref = evo_lib.lower_std(hl)
    info.update(mode="fast", budget=budget, programs=[], budget_unit="clock seconds" if clock else "work (model) seconds",
                reproducible=not clock)
    ck = _key(ref, n, clock)
    cf = _cache_dir() / (ck + ".json")
    if use_cache and cf.exists():
        try:
            d = json.loads(cf.read_text())
            c = [(g, tuple(q)) for g, q in d["circuit"]]
            if d.get("v") == CACHE_VERSION and d.get("budget", 0) >= 0.9 * budget and evo_lib.key(c) <= evo_lib.key(ref):
                ok, how = prove_fast(qc, c, ref, names, max(deadline, time.time() + 5) if clock else time.time() + PROOF_WORK_SEC, ref_path)
                if ok is True and qc.REQUIRE_PROOF and not qc.is_proof(how):
                    info["cache"] = f"hit ignored ({how}, --require-proof)"
                elif ok is True:
                    info["cache"] = "hit, proven again: " + how
                    info["verification"] = how
                    return ref, c, d["how"] + "+cache"
                info["cache"] = "hit ignored (" + how + ")"
        except Exception as e:  # a broken cache file is only ignored
            info["cache"] = f"ignored ({e!r})"[:80]
    cands = []
    cap = lambda left: max(0.5, left) if clock else max(5.0, WORK_CAP_FACTOR * budget * SEARCH_SHARE)
    units = budget * SEARCH_SHARE    # work mode: model seconds left for the search
    try:
        cands.append(("input+fold", qc.limited(cap(budget * SEARCH_SHARE), evo_lib.fold_cancel, ref, n)))
    except qc._TO:
        info["fold"] = "timeout"; info["reproducible"] = False
    units -= FOLD_RATE * len(ref)
    search_end = t0 + budget * SEARCH_SHARE
    best_key, idle = (evo_lib.key(cands[0][1]) if cands else None), 0
    for nm in FAST_ORDER:
        if PATIENCE and idle >= PATIENCE:
            info["programs"].append((nm[6:], "not started (early stop)")); continue
        left = (search_end - time.time()) if clock else units
        if left < MIN_START:
            info["programs"].append((nm[6:], "not started (budget)")); continue
        pred = predict_sec(nm, len(ref), n)
        if pred > SKIP_FACTOR * left:
            info["programs"].append((nm[6:], f"skipped (predicted {pred:.1f} s > {SKIP_FACTOR} x {left:.1f} s left)")); continue
        ts = time.time()
        try:
            m = qc._mod(qc.EV / "programs" / f"{nm}.py")
            c = qc.limited(cap(left), lambda: evo_lib.fold_cancel(
                [(g, tuple(q)) for g, q in bench_hook.run_start(m, hl, n)], n))
            cands.append((nm[6:], c))
            k = evo_lib.key(c)
            if best_key is None or (k[0], k[1]) < (best_key[0], best_key[1]):
                best_key, idle = k, 0
            else:
                idle += 1
            info["programs"].append((nm[6:], round(time.time() - ts, 2), evo_lib.cx(c), evo_lib.tcount(c)))
            units -= max(pred, MIN_CHARGE)
        except qc._TO:
            info["programs"].append((nm[6:], f"cut at limit after {time.time() - ts:.1f} s"))
            if not clock:
                info["reproducible"] = False
            units -= max(pred, MIN_CHARGE)
        except Exception as e:
            info["programs"].append((nm[6:], f"error {e!r}"[:60]))
    cands.sort(key=lambda x: evo_lib.key(x[1]))
    best_name, best = None, ref
    seen = set()
    proof_deadline = max(deadline, time.time() + PROOF_EXTRA)  # a proven result is worth more than keeping the budget
    for name, c in cands:
        if not clock:
            proof_deadline = time.time() + PROOF_WORK_SEC
        k = evo_lib.key(c)
        if k in seen:
            continue
        seen.add(k)
        if k >= evo_lib.key(ref):
            break  # nothing better than the input among the rest
        ok, how = prove_fast(qc, c, ref, names, proof_deadline, ref_path)
        info.setdefault("proofs", []).append((name, ok, how, round(time.time() - t0, 2)))
        if ok is True and qc.REQUIRE_PROOF and not qc.is_proof(how):
            info.setdefault("rejected", []).append(f"{name}: {how} (--require-proof)")
            ok = None
        if ok is True:
            best_name, best = f"fast:{name}", c
            info["verification"] = how
            break
        if len(info["proofs"]) >= 3:
            break
    info["seconds"] = round(time.time() - t0, 2)
    if not best_name:
        info["verification"] = "input-returned"
    if best_name and use_cache:
        try:
            cf.parent.mkdir(parents=True, exist_ok=True)
            tmp = cf.with_suffix(f".{os.getpid()}.tmp")
            tmp.write_text(json.dumps({"v": CACHE_VERSION, "budget": budget, "how": best_name, "circuit": best}))
            os.replace(tmp, cf)
        except OSError:
            pass
    return ref, best, best_name
