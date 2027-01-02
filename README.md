# Complete bipartite parity networks: CX count, depth and ancillas

Part of the Temporal Compensator Engine (TCE) research project on resource-efficient quantum circuits.

**Problem.** Two registers hold p and r bits, p <= r. Using only CNOT (CX) gates with all-to-all connectivity, make every parity a_i XOR b_j appear on some wire, then restore all inputs. Such a network implements a layer of p·r independently weighted pair-parity phases.

**Status.** Preprints with proofs and programs. No independent human expert has reviewed them. Corrections are welcome.

## Results

The main paper of release 2.0 is [Count–depth–ancilla trade-offs in complete bipartite parity networks](papers/complete_bipartite/paper.pdf), [doi:10.5281/zenodo.25895474](https://doi.org/10.5281/zenodo.25895474). It treats two regimes that must not be mixed.

**Fixed p, growing r.** Write C_min = pr + r + 2p - 2.

| CX gates | Clean ancillas | Minimum depth, fixed p >= 2 |
| --- | --- | --- |
| C_min, proved to be the exact minimum | any number | 3r/2 + O(1); exactly ceil(3r/2) + 3 for p = 2, r >= 5 |
| C_min + 1 | any number | at least (1 + 1/p) r - O(1) |
| C_min + 2 | none, p >= 3 | at most 4r/3 + O(1); the constant 4/3 is optimal for p = 3 |
| C_min + 2 | one | r + O(1) |

Each row allows at most the given number of gates. The O(1) terms depend on p, and the asymptotic statements are for fixed p and r to infinity. A circuit with C_min gates was known (Cao et al., arXiv:2509.10070); the matching lower bound for general p is what the paper adds.

**Square case p = r = m, small depth first.** Without ancillas an explicit schedule has

    CX depth  D <= m + 4 sqrt(2m) + O(log m)
    CX count  C  = m² + O(m^(3/2))

Direct compute/uncompute has depth 2m. In a restricted model with fixed cyclic reads at least m + sqrt(2m) - O(1) layers are necessary. For unrestricted ancilla-free networks the best lower bound we know is m + 3 (m >= 3), and depth m + O(log m) remains open. These square-case results first appeared in release 1.0.0 of this repository, in the paper [Ancilla-free bipartite parity coverage in depth m + O(sqrt m)](papers/ancilla_free/note.pdf), which is kept here unchanged.

| m | Direct | Explicit schedule | Greedy variant | Cyclic, one clean ancilla |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 128 | 158 | 136 | 87 |
| 128 | 256 | 251 | 225 | 155 |
| 256 | 512 | 411 | 380 | 287 |
| 512 | 1024 | 717 | 674 | 547 |
| 1024 | 2048 | 1287 | 1242 | 1063 |

All depths are CX depths of gate lists, not hardware measurements. At the five tabulated sizes, Cyclic with one clean ancilla achieves the lowest CX depth.

**Scope.** The lower bounds concern CX networks that make every parity appear as a whole label and restore every wire in place. They are not lower bounds for every way of implementing the same unitary, and they say nothing about routing, noise or hardware.

## Contents

| Path | What it is |
| --- | --- |
| [papers/complete_bipartite/](papers/complete_bipartite/) | The paper of release 2.0, PDF and LaTeX source |
| [papers/ancilla_free/](papers/ancilla_free/) | The paper of release 1.0, unchanged |
| [experiments/count_depth/](experiments/count_depth/) | Checks for Sections 3 to 6 of the new paper: circuits, proof steps, second checker, exhaustive searches, gate |
| [experiments/parity/](experiments/parity/) | Square case (Section 7): generators, checkers and the gate of release 1.0, unchanged |
| [evidence/](evidence/) | Recorded outputs and tables |
| [reports/negative_results.md](reports/negative_results.md) | What did not work in the square case, and limits |
| [RELEASE_NOTES.md](RELEASE_NOTES.md) | What changed in 2.0.0 |
| [manifest.json](manifest.json) | SHA-256 of every file except itself |

## Reproduce

Python 3.10 or later and g++ with OpenMP. No Python packages. Node.js is optional.

    python3 experiments/count_depth/gate.py --out receipt/count_depth
    python3 experiments/parity/gate.py --out receipt/parity

The first takes one to two minutes and ends with `COUNT_DEPTH_GATE_COMPLETE` and an empty `failed` list. With `--long` it also repeats the search for two hubs and five leaves. The second takes one to two minutes and about 3 GB of memory; its last line starts with `PARITY_GATE_COMPLETE {"passed": 16, "failed": []`.

Further scripts for the square case, run from `experiments/parity/`:

| Command | Purpose |
| --- | --- |
| `python3 crossover.py` | The size at which each schedule beats Direct |
| `python3 compare.py` | All 54 rows of the recorded comparison, about two minutes |
| `python3 timetable_stress.py` | 3019 parameter choices of the explicit schedule, several minutes |
| `python3 capacity_condition_test.py` | Cases covered only by the sharper condition in the proof |
| `python3 audits/serial_moving_break_audit.py` | Separate audit of the serial variant |
| `python3 unitary_check.py` | Full unitaries for m = 2, 3, 4; needs NumPy and Qiskit |

The checks support the implementation and the finite claims. They do not replace the proofs.

## Related work of this project

- *Cyclic parity schedules and depth bounds for restored bipartite phase layers* (2026), [doi:10.5281/zenodo.25721325](https://doi.org/10.5281/zenodo.25721325). One clean ancilla: depth m + O(log m). With floor(rho m) clean ancillas: leading depth 2m/(2+rho). Lower bound m + 3 for m >= 3.
- [tce-sparse-sim](https://github.com/MykolaBulavkin/tce-sparse-sim), a sparse simulator for circuits dominated by permutation and phase gates, including an [arithmetic check of MQT Bench circuits](https://github.com/MykolaBulavkin/tce-sparse-sim/blob/eb1db9b2bd286e5de277cd4d1e5cd9717acae690/examples/mqt_bench_arithmetic_check.py).

## Acknowledgement and transparency

Chengzhuo Xu shared an unpublished ancilla-free batching construction that motivated the square-case schedule; it is described with permission. This does not imply co-authorship, endorsement or review.

The constructions, proofs, code and text were developed with substantial assistance from Claude (Anthropic) and ChatGPT (OpenAI), which cross-checked each other's work. There has been no independent human expert review. The author takes responsibility for the content. Corrections are welcome.

## Licence and citation

Code: MIT ([LICENSE](LICENSE)). Papers, reports and other text: CC BY 4.0 ([LICENSE-TEXT](LICENSE-TEXT)). To cite the paper of release 2.0, use [doi:10.5281/zenodo.25895474](https://doi.org/10.5281/zenodo.25895474); details are in [CITATION.cff](CITATION.cff).
