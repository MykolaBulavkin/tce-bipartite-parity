"""Finite-size crossover against Direct (depth 2m), as quoted in Section 4 of the paper.
Explicit timetable: every m = 20..160. Greedy overlap: every even m = 60..112, every step l = 2..m/2 (no time limit is reached).
Run: python3 crossover.py   (Python 3.10+, g++; a few seconds to a minute). Every circuit is label-checked."""
import pathlib, subprocess, sys, tempfile
import timetable as T
HERE = pathlib.Path(__file__).resolve().parent
wins, proved = [], []
for m in range(20, 161):
    r = T.search(m)
    if not r: continue
    d, _ = T.check(m, r[3])
    if d < 2*m: wins.append(m)
    if r[0] < 2*m: proved.append(m)
assert wins == list(range(117, 161)) and proved == list(range(146, 161)), (wins, proved)
print("EXPLICIT below Direct at every m = 117..160 and at no m = 20..116; proved bound below 2m from m = 146")
tmp = tempfile.mkdtemp(); exe = f"{tmp}/overlap"
subprocess.run(["g++", "-O2", "-std=c++17", "-fpermissive", "-w", "-DLIM=600", "-o", exe, str(HERE/"overlap.cpp")], check=True)
sign = {}
for m in range(60, 113, 2):
    f = f"{tmp}/g{m}.txt"
    subprocess.run([exe, str(m), "2", str(m//2), "1", f], check=True, stdout=subprocess.DEVNULL)
    out = subprocess.run([sys.executable, str(HERE/"check_gates.py"), f], check=True, capture_output=True, text=True).stdout
    assert "VERIFIED" in out; d = int(out.split("depth=")[1].split()[0]); sign[m] = (d > 2*m) - (d < 2*m)
assert all(sign[m] == 1 for m in range(60, 76, 2)) and sign[76] == -1 and sign[78] == 0 and all(sign[m] == -1 for m in range(80, 113, 2)), sign
print("GREEDY above Direct at even m = 60..74, below at 76, equal at 78, below at even m = 80..112")
print("CROSSOVER_COMPLETE")
