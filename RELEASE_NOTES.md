# Release 2.0.0

New paper: **Count–depth–ancilla trade-offs in complete bipartite parity networks** (`papers/complete_bipartite/`). It joins the square-case results of release 1.0.0 with new results on rectangular layers:

- the exact minimum CX count pr + r + 2p - 2, for any number of clean ancillas;
- the minimum depth at this count: exactly ceil(3r/2) + 3 for p = 2 and r >= 5, and 3r/2 + O(1) for every fixed p >= 2;
- the effect of a few additional gates: with one more gate the depth stays at least (1 + 1/p) r - O(1); two more gates and one clean ancilla give r + O(1); two more gates without ancillas give at most 4r/3 + O(1) for p >= 3.

New programs and recorded outputs: `experiments/count_depth/`, `evidence/count_depth/`.

Unchanged from release 1.0.0: the paper `papers/ancilla_free/`, the programs `experiments/parity/`, the evidence `evidence/parity/`, the report on negative results and the licences. Updated: `README.md`, `CITATION.cff`, `manifest.json`.

No independent human expert has reviewed the papers. The work was developed with substantial assistance from AI systems. No priority is claimed.
