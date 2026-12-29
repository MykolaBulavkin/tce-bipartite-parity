"""Bounded reproduction gate for the ancilla-free parity collection (CX-only, all-to-all, exact GF(2) labels).
Run from anywhere: python3 gate.py [--out DIR]     Python 3.10+, g++ with OpenMP; no Python packages.
At most 4 processes at once, about 1-2 minutes, about 3 GB of memory. Any mismatch gives exit code 1.
Not covered: phases/unitaries (unitary_check.py), m = 4 searches, one-ancilla searches, the proofs."""
import argparse, hashlib, json, pathlib, platform, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
HERE = pathlib.Path(__file__).resolve().parent
MB, GP = HERE, HERE/"audits"

EXPLICIT = {64: (158, 4894), 128: (251, 18263), 256: (411, 71361), 512: (717, 275893), 1024: (1287, 1088405)}
GREEDY = {64: (13, 136, 5032), 128: (22, 225, 18539), 256: (26, 380, 71909), 512: (40, 674, 277992), 1024: (67, 1242, 1086515)}

LABELS = r'''
import sys
def check(m, n, gates):
    """Written for this gate; shares no code with the generators. Returns ASAP CX depth and CX count."""
    lab = [1 << i if i < 2*m else 0 for i in range(n)]; start = list(lab); d = [0]*n; low = (1 << m) - 1; pairs = set()
    for c, t in gates:
        assert c != t
        lab[t] ^= lab[c]; d[c] = d[t] = 1 + max(d[c], d[t]); a, b = lab[t] & low, lab[t] >> m
        if a and b and not a & (a-1) and not b & (b-1): pairs.add((a, b))
    assert lab == start, "not restored"; assert len(pairs) == m*m, "pairs missing"
    return max(d), len(gates)
'''
NEGATIVE = LABELS + r'''
import timetable as T
b, K, a, g = T.search(64); flat = [x for L in g for x in L]; assert check(64, 128, flat) == (158, 4894)
bad = 0
for i in (0, 700, 2500, len(flat)-1):
    for mut in (flat[:i] + flat[i+1:], flat[:i] + [flat[i][::-1]] + flat[i+1:]):
        try: check(64, 128, mut)
        except AssertionError: bad += 1
print("NEGATIVE", bad, "of 8 detected")
'''
def explicit(m): return LABELS + f'''
import timetable as T
b, K, a, g = T.search({m})
for L in g: w = [x for e in L for x in e]; assert len(w) == len(set(w))
d, n = check({m}, 2*{m}, [x for L in g for x in L]); assert len(g) <= b; print("EXPLICIT", {m}, d, n)
'''
def schedules(): return LABELS + '''
import parity_schedules as P
print("DIRECT", *check(1024, 2048, P.direct(1024))); print("CYCLIC", *check(1024, 2049, P.cyclic(1024)))
'''
def greedy(m, tmp): return LABELS + f'''
import subprocess
subprocess.run([r"{tmp}/overlap", "{m}", "{GREEDY[m][0]}", "{GREEDY[m][0]}", "1", r"{tmp}/g{m}.txt"], check=True, stdout=subprocess.DEVNULL)
r = [tuple(map(int, x.split())) for x in open(r"{tmp}/g{m}.txt")]; print("GREEDY", {m}, *check({m}, 2*{m}, r[1:]))
'''

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out"); out = ap.parse_args().out
    t0 = time.time(); tmp = tempfile.mkdtemp()
    subprocess.run(["g++", "-O2", "-std=c++17", "-fpermissive", "-w", "-DLIM=600", "-o", f"{tmp}/overlap", str(MB/"overlap.cpp")], check=True)
    subprocess.run(["g++", "-O2", "-fopenmp", "-std=c++17", "-o", f"{tmp}/exhaust", str(MB/"exhaust.cpp")], check=True)
    py = lambda code: [sys.executable, "-c", code]
    jobs = {"exhaust_m3": ([f"{tmp}/exhaust", "3", "3"], ["total depth 5: impossible", "total depth 6: POSSIBLE"]),
            "exhaust_m2": ([f"{tmp}/exhaust", "2", "2"], ["total depth 3: impossible", "total depth 4: POSSIBLE"]),
            "explicit_audit": ([sys.executable, str(GP/"explicit_overlap_audit.py")], ["INDEPENDENT_OK 900 parameter triples; 147"]),
            "window": ([sys.executable, str(GP/"window_bound_check.py")], ["WINDOW_BOUND_CHECK_COMPLETE"]),
            "negative": (py(NEGATIVE), ["NEGATIVE 8 of 8 detected"]),
            "schedules": (py(schedules()), ["DIRECT 2048 2097152", "CYCLIC 1063 1053676"])}
    for m, (d, n) in EXPLICIT.items(): jobs[f"explicit_{m}"] = (py(explicit(m)), [f"EXPLICIT {m} {d} {n}"])
    for m, (l, d, n) in GREEDY.items(): jobs[f"greedy_{m}"] = (py(greedy(m, tmp)), [f"GREEDY {m} {d} {n}"])
    def run(item):
        name, (cmd, want) = item; t = time.time()
        r = subprocess.run(cmd, cwd=MB, capture_output=True, text=True, timeout=900)
        ok = r.returncode == 0 and all(w in r.stdout for w in want)
        print(("ok   " if ok else "FAIL ") + name, round(time.time()-t, 1), "s", flush=True)
        return name, {"ok": ok, "expected": want, "output_tail": (r.stdout + r.stderr)[-1200:]}
    order = sorted(jobs.items(), key=lambda x: -("1024" in x[0] or x[0] in ("exhaust_m3", "schedules")))
    with ThreadPoolExecutor(4) as ex: res = dict(ex.map(run, order))
    src = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
           [MB/f for f in ("timetable.py", "parity_schedules.py", "overlap.cpp", "exhaust.cpp")] + [GP/f for f in ("explicit_overlap_audit.py", "window_bound_check.py")]}
    bad = sorted(k for k, v in res.items() if not v["ok"])
    rec = {"python": platform.python_version(), "system": platform.system(), "machine": platform.machine(), "sources_sha256": src, "results": res}
    if out: p = pathlib.Path(out); p.mkdir(parents=True, exist_ok=True); (p/"parity_gate_receipt.json").write_text(json.dumps(rec, indent=1, sort_keys=True))
    print("PARITY_GATE_COMPLETE", json.dumps({"passed": len(res)-len(bad), "failed": bad, "python": rec["python"], "seconds": round(time.time()-t0)}))
    return 1 if bad else 0
if __name__ == "__main__": sys.exit(main())
