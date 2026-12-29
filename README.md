# Ancilla-free bipartite parity coverage in depth m + O(sqrt m)

Part of the Temporal Compensator Engine (TCE) research project on resource-efficient quantum circuits.

**Problem.** Two registers hold m bits each. Using only CNOT (CX) gates, make every parity a_i XOR b_j appear on some wire, then restore all inputs. Such a network implements a layer of m² independently weighted pair-parity phases.

**Result.** With all-to-all connectivity and no ancilla, an explicit schedule achieves

    CX depth  D <= m + 4 sqrt(2m) + O(log m)
    CX count  C  = m² + O(m^(3/2))

Direct compute/uncompute has depth 2m. In a restricted model with fixed cyclic reads, a lower bound m + sqrt(2m) - O(1) shows that the sqrt(m) term is needed. For unrestricted networks the best lower bound we know is m + 3 (for m >= 3), and depth m + O(log m) remains open.

| m | Direct | Explicit schedule | Greedy variant | Cyclic, one clean ancilla |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 128 | 158 | 136 | 87 |
| 128 | 256 | 251 | 225 | 155 |
| 256 | 512 | 411 | 380 | 287 |
| 512 | 1024 | 717 | 674 | 547 |
| 1024 | 2048 | 1287 | 1242 | 1063 |

CX depth of generated gate lists, not hardware measurements. The explicit schedule was shallower than Direct at every tested m from 117 to 160 and at no tested m from 20 to 116. At the five tabulated sizes, Cyclic with one clean ancilla achieves the lowest CX depth.

## Contents

| Path | What it is |
| --- | --- |
| [papers/ancilla_free/note.pdf](papers/ancilla_free/note.pdf) | The paper, with LaTeX source beside it |
| [experiments/parity/](experiments/parity/) | Generators, checkers and the reproduction gate |
| [evidence/parity/](evidence/parity/) | Recorded comparison table and gate results from two machines |
| [reports/negative_results.md](reports/negative_results.md) | What did not work, and limits |
| [manifest.json](manifest.json) | SHA-256 of every file |

## Reproduce

Python 3.10 or later and g++ with OpenMP. No Python packages. About 3 GB of memory and one to two minutes:

    python3 experiments/parity/gate.py --out receipt

The last line should start with `PARITY_GATE_COMPLETE {"passed": 16, "failed": []`. The gate rebuilds the explicit, greedy, Direct and Cyclic circuits of the table, checks every label exactly, reruns two separate audits and the exhaustive search for m = 2 and 3, and confirms that eight damaged circuits are rejected.

Further scripts, run from `experiments/parity/`:

| Command | Purpose |
| --- | --- |
| `python3 crossover.py` | The size at which each schedule beats Direct |
| `python3 compare.py` | All 54 rows of the recorded comparison, about two minutes |
| `python3 timetable_stress.py` | 3019 parameter choices of the explicit schedule, several minutes |
| `python3 capacity_condition_test.py` | Cases covered only by the sharper condition in the proof |
| `python3 audits/serial_moving_break_audit.py` | Separate audit of the serial variant |
| `python3 unitary_check.py` | Full unitaries for m = 2, 3, 4; needs NumPy and Qiskit |

The checks support the implementation. They do not replace the proofs, and they say nothing about routing, noise or hardware.

## Related work of this project

- *Cyclic parity schedules and depth bounds for restored bipartite phase layers* (2026), [doi:10.5281/zenodo.25721325](https://doi.org/10.5281/zenodo.25721325). One clean ancilla: depth m + O(log m). With floor(rho m) clean ancillas: leading depth 2m/(2+rho). Lower bound m + 3 for m >= 3.
- [tce-sparse-sim](https://github.com/MykolaBulavkin/tce-sparse-sim), a sparse simulator for circuits dominated by permutation and phase gates, including an [arithmetic check of MQT Bench circuits](https://github.com/MykolaBulavkin/tce-sparse-sim/blob/eb1db9b2bd286e5de277cd4d1e5cd9717acae690/examples/mqt_bench_arithmetic_check.py).

## Acknowledgement and transparency

Chengzhuo Xu shared an unpublished ancilla-free batching construction that motivated this work; it is described with permission. This does not imply co-authorship, endorsement or review.

The construction, proofs, code and text were developed with substantial assistance from Claude (Anthropic) and ChatGPT (OpenAI), which cross-checked each other's work. There has been no independent human expert review. The author takes responsibility for the content. Corrections are welcome.

## Licence and citation

Code: MIT ([LICENSE](LICENSE)). Paper, reports and other text: CC BY 4.0 ([LICENSE-TEXT](LICENSE-TEXT)). To cite, see [CITATION.cff](CITATION.cff).
