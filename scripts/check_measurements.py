"""Recompute the headline numbers of the README table "Measured results" from the raw files in results/measurements/.

Run:  python scripts/check_measurements.py        (prints the numbers; exit code 1 if one differs from the README value)

The raw files are copies of the result tables of the measurement runs (see results/measurements/README.md).  A circuit counts for a tool only if the
output of that tool was checked against the input independently (column `check` == equal, or, for qoptct's own proofs, `verified`).
"""
import csv
import pathlib
import re
import sys

M = pathlib.Path(__file__).resolve().parents[1] / "results" / "measurements"
bad = []


def expect(name, got, want):
    ok = got == want
    print(("ok   " if ok else "DIFF ") + f"{name}: {got}" + ("" if ok else f"  (README says {want})"))
    if not ok:
        bad.append(name)


def common(path, group, tools, ok_col):
    rows = {}
    for r in csv.DictReader(open(path)):
        if group is None or r["group"] == group:
            rows.setdefault(r["circuit"], {})[r["tool"]] = r
    keep = [c for c, t in rows.items() if all(x in t and ok_col(t[x]) for x in tools)]
    return keep, {x: sum(int(rows[c][x]["cx"]) for c in keep) for x in tools}, rows


# --- R6: rot optimize --blocks (CX, circuits checked for all tools) ---
eq = lambda r: r["check"] == "equal"
for group, n, want in [("qasmbench", 42, dict(input=2423, ours=2265, ours_blocks=1340, qiskit_o3=1399, tket=1365)),
                       ("mqt_num", 48, dict(input=3185, ours=3127, ours_blocks=3083, qiskit_o3=3113, tket=3101))]:
    keep, sums, _ = common(M / "R6" / "results.csv", group, list(want), eq)
    expect(f"R6 {group}: circuits", len(keep), n)
    expect(f"R6 {group}: CX sums", sums, want)

# --- R4: rot optimize (CX), QASMBench 42 and MQT 49 circuits (the 41-circuit table of R4 also needs PyZX) ---
for group, n, want in [("qasmbench", 42, dict(input=2423, ours=2265, qiskit_o3=1399, tket=1365)),
                       ("mqt_num", 49, dict(input=3410, ours=3324, qiskit_o3=3338, tket=3312))]:
    keep, sums, _ = common(M / "R4" / "results.csv", group, list(want), eq)
    expect(f"R4 {group}: circuits", len(keep), n)
    expect(f"R4 {group}: CX sums", sums, want)

# --- R7: rot pauli on VQE / QAOA / QNN (CX): 28 circuits that every tool except TKET got checked ---
ver = lambda r: r["verified"] == "True"
tools = ["input", "ours", "pauli", "qiskit_o3", "qiskit_lit"]
rows = {}
for r in csv.DictReader(open(M / "R7" / "results.csv")):
    rows.setdefault(r["circuit"], {})[r["tool"]] = r
k28 = [c for c, t in rows.items() if all(x in t and ver(t[x]) for x in tools)]
expect("R7 circuits (all but TKET)", len(k28), 28)
expect("R7 CX sums (all but TKET)", {x: sum(int(rows[c][x]["cx"]) for c in k28) for x in tools},
       dict(input=1908, ours=1894, pauli=993, qiskit_o3=1890, qiskit_lit=5557))
k18 = [c for c in k28 if "tket" in rows[c] and ver(rows[c]["tket"])]
expect("R7 circuits (with TKET)", len(k18), 18)
expect("R7 CX sums (with TKET)", {x: sum(int(rows[c][x]["cx"]) for c in k18) for x in tools + ["tket"]},
       dict(input=1524, ours=1510, pauli=763, qiskit_o3=1506, qiskit_lit=4244, tket=1506))
better = sum(int(rows[c]["pauli"]["cx"]) < int(rows[c]["qiskit_o3"]["cx"]) for c in k28)
equal = sum(int(rows[c]["pauli"]["cx"]) == int(rows[c]["qiskit_o3"]["cx"]) for c in k28)
worse = sum(int(rows[c]["pauli"]["cx"]) > int(rows[c]["qiskit_o3"]["cx"]) for c in k28)
expect("R7 pauli vs Qiskit O3 (fewer/equal/more CX)", (better, equal, worse), (12, 16, 0))

# --- F2: --fast against the default mode on the 23 Amy circuits (CX, T, all checked) ---
txt = (M / "F2" / "amy_table.md").read_text()
rows23 = [l for l in txt.splitlines() if l.startswith("| ") and ".qc |" in l]
tot = {"qiskit": [0, 0], "default": [0, 0], "fast": [0, 0]}
for l in rows23:
    cells = [c.strip() for c in l.strip("|").split("|")]
    for key, i in (("qiskit", 3), ("default", 4), ("fast", 5)):
        cx, t = map(int, re.match(r"(\d+)/(\d+)", cells[i]).groups())
        tot[key][0] += cx; tot[key][1] += t
    assert all("[proved-exact]" in cells[i] for i in (4, 5)), l
expect("F2 circuits", len(rows23), 23)
expect("F2 default CX/T", tot["default"], [1855, 1683])
expect("F2 --fast CX/T", tot["fast"], [1933, 1687])
expect("F2 Qiskit level 3 CX/T", tot["qiskit"], [2861, 3076])
cpu = {k: float(v) for k, v in re.findall(r"^\s+(default|--fast) \[\d+, \d+, ([\d.]+),", txt, re.M)}
expect("F2 CPU seconds (default, --fast)", (cpu.get("default"), cpu.get("--fast")), (697.73, 140.91))

# --- V12: qoptct check on 327 outputs of other compilers (from the generated table) ---
v = (M / "V12" / "tables.md").read_text()
row = next(l for l in v.splitlines() if l.startswith("| ALL | 327 |"))
expect("V12 ALL (eps 1e-12): PROVED / WITHIN-EPS / REFUTED / UNKNOWN", [int(x) for x in row.split("|")[3:7]], [105, 163, 6, 53])

print("\nALL README NUMBERS REPRODUCED" if not bad else "\nDIFFERENCES: " + ", ".join(bad))
sys.exit(1 if bad else 0)
