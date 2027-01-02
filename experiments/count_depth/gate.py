"""Reproduction gate for Sections 3-6 of papers/complete_bipartite/paper.pdf (CX-only, all-to-all, exact GF(2) labels).

Run from anywhere: python3 gate.py [--out DIR] [--long]     Python 3.10+ and g++; no Python packages.
Node.js is used for the second checker if it is installed; otherwise that item is reported as skipped.
--long adds the search for K(2,5) at depth 11.  The jobs run one after another.  Any mismatch gives exit code 1.
The checks support the implementation and the finite claims.  They do not replace the proofs.
"""
import argparse
import csv
import io
import json
import pathlib
import platform
import shutil
import subprocess
import sys
import tempfile
import time

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--long", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        for name in ("two_hub_depth", "two_hub_depth_symmetric"):
            subprocess.run(["g++", "-O2", "-std=c++17", "-o", f"{tmp}/{name}", str(HERE / "searches" / f"{name}.cpp")], check=True)
        py, srch = sys.executable, HERE / "searches"
        count, depth = [py, str(srch / "count_search.py")], [py, str(srch / "depth_search.py")]
        sym, plain, big = [f"{tmp}/two_hub_depth_symmetric"], [f"{tmp}/two_hub_depth"], "100000000"
        jobs = {
            "verify": ([py, str(HERE / "verify.py"), "--csv", f"{tmp}/examples.csv"], ["ALL CHECKS PASSED"]),
            "count K(2,2)=8, lower": (count + ["2", "2", "0", "7"], ["feasible=False"]),
            "count K(2,2)=8, upper": (count + ["2", "2", "0", "8"], ["feasible=True"]),
            "count K(2,3)=11, lower": (count + ["2", "3", "0", "10"], ["feasible=False"]),
            "count K(2,3)=11, upper": (count + ["2", "3", "0", "11"], ["feasible=True"]),
            "depth K(2,2)=4, lower": (depth + ["2", "2", "0", "8", "3"], ["feasible=False"]),
            "depth K(2,2)=4, lower, one ancilla": (depth + ["2", "2", "1", "8", "3"], ["feasible=False"]),
            "depth K(2,2)=4, upper": (depth + ["2", "2", "0", "8", "4"], ["feasible=True"]),
            "depth K(2,3)=8, program 1, lower": (plain + ["3", "7"], ["feasible=0"]),
            "depth K(2,3)=8, program 2": (sym + ["3", "8", big], ['"depth_cap":7,"status":"unsat"', '"depth_cap":8,"status":"sat"']),
            "depth K(2,4)=9, program 1, lower": (plain + ["4", "8"], ["feasible=0"]),
            "depth K(2,4)=9, program 2": (sym + ["4", "9", big], ['"depth_cap":8,"status":"unsat"', '"depth_cap":9,"status":"sat"']),
        }
        if args.long:
            jobs["depth K(2,5)=11, program 2"] = (sym + ["5", "11", big], ['"depth_cap":10,"status":"unsat"', '"depth_cap":11,"status":"sat"'])
        node = shutil.which("node")
        if node:
            jobs["second checker"] = ([node, str(HERE / "check_schedules.mjs")], ['"strictSeparationR193Through10000": true'])
        results = {}
        for name, (cmd, expected) in jobs.items():
            t = time.time()
            p = subprocess.run(cmd, capture_output=True, text=True)
            ok = p.returncode == 0 and all(x in p.stdout for x in expected)
            results[name] = {"ok": ok, "expected": expected, "seconds": round(time.time() - t, 1), "output_tail": p.stdout[-3000:]}
            print(("ok    " if ok else "FAILED"), name, flush=True)
        made = pathlib.Path(tmp, "examples.csv")
        recorded = (ROOT / "evidence" / "count_depth" / "examples.csv").read_text()
        ok = made.exists() and list(csv.reader(io.StringIO(made.read_text()))) == list(csv.reader(io.StringIO(recorded)))
        results["table of examples equals the recorded one"] = {"ok": ok}
        print(("ok    " if ok else "FAILED"), "table of examples")
    summary = {"passed": sum(r["ok"] for r in results.values()), "failed": [k for k, r in results.items() if not r["ok"]],
               "skipped": [] if node else ["second checker (node not found)"], "seconds": round(time.time() - t0)}
    if args.out:
        out = pathlib.Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "receipt.json").write_text(json.dumps({"machine": platform.machine(), "python": platform.python_version(),
                                                      "summary": summary, "results": results}, indent=1, sort_keys=True) + "\n")
    print("COUNT_DEPTH_GATE_COMPLETE", json.dumps(summary))
    return 1 if summary["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
