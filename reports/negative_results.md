# Negative results and limitations

What did not work, or works only under stated conditions. Each item describes a specific study. None of them shows that a whole research direction is impossible.

## 1. Parity coverage

The ancilla-free overlapped schedule has CX depth at most m + 4 sqrt(2m) + O(log m) with all-to-all connectivity. It is not the best choice at every size (CX depth, computed from gate lists):

| m | Direct, 0 ancillas | Serial break, 0 | Explicit overlap, 0 | Greedy overlap, 0 | Cyclic, 1 clean ancilla |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 128 | 141 | 158 | 136 | 87 |
| 128 | 256 | 243 | 251 | 225 | 155 |
| 1024 | 2048 | 1360 | 1287 | 1242 | 1063 |

- At m = 64 all three moving-break variants shown have greater CX depth than Direct.
- With one clean ancilla, the Cyclic schedule is shallower than both overlapped schedules at all five sizes in the paper.
- Whether depth m + O(log m) is possible without an ancilla is open. We looked for such a schedule and did not find one.

**Approaches that cannot reach m + O(log m):**

- **Fixed cyclic reads.** If every cyclic difference must be read at least m-1 times and register A changes only by CX inside A, the length W satisfies (H+1)(H+2) >= 2m with H = W-(m-1). Proof: Theorem 2 of the [paper](../papers/ancilla_free/note.pdf). Networks that change the differences they need, or use B-to-A gates, are not covered.
- **Walking on a fixed tree.** Suppose m targets each visit all m vertices of a fixed tree, every edge control serves one target per round, and start and end are free. With tree diameter d and m >= 3, W >= max(2m-2-d, d-1+ceil(m/2)), so W >= 5m/4 - O(1).
  *Proof.* A covering walk must traverse each edge outside the simple start-to-end path at least twice and each edge on that path at least once, which gives at least 2(m-1)-d steps. For the second bound take two leaves at distance d. Each target visits both, and leaving the first and arriving at the second are at least d-1 rounds apart, so the earlier of the two uses a leaf edge by round W-d+1. The two leaf edges serve at most 2(W-d+1) such uses, and there are m targets.
- **A circuit followed by its exact reverse.** The reverse half visits no new labels. On 2m wires plus at most one ancilla a layer has at most m CX, and each creates at most one requested label, so the first half needs at least m layers and the total is at least 2m.

**Small sizes.** The minimum depths for m = 2 and 3 are 4 and 6 with zero, one or two clean ancillas ([earlier note](https://doi.org/10.5281/zenodo.25721325)), so Direct is optimal there. For m = 4 the minimum is 7 or 8 with at most one clean ancilla; depth 7 is undecided. A search that stopped on time or memory is not an impossibility result.

## 2. Preparing a state is not implementing the operator

We tested whether the Cyclic schedule helps to prepare weighted graph states from a known product input. On a dense 8-by-8 case an existing path-based circuit without an ancilla needed fewer CX than the Cyclic version with one, and had higher simulated fidelity in a model with independent phase errors per CX. Its CX depth was larger, and adding idle noise could change the ranking. The study was closed as negative for Cyclic. The circuits and data are not part of this release.

## 3. A faster phase block need not give a faster adder

In our 64-bit Draper adder comparison with identical Fourier transforms, replacing the direct phase block by the one-ancilla Cyclic block made the complete adder deeper and slightly larger. The block's lower depth does not fit the timing of the surrounding transform. We claim no improved adder. For addition itself see Nie, Tang, Sun and Zi, [arXiv:2610.34446](https://arxiv.org/abs/2610.34446): an exact ancilla-free adder with O(n) gates and O(log n) depth in the X/CNOT/Toffoli model. The data are not part of this release.

## 4. Structured compiler

An earlier compiler study chose among structured constructions and existing tools. Its data are not part of this release, so only the qualitative outcome is given.

- The ancilla-free path strategy gave no joint improvement of CX count and depth on the held-out graphs.
- The strict wins of the frozen selector occurred only with full connectivity, not on grid or line targets, and none was in CX count. Most decisions were ties with the best reference.
- Extra structural features helped on new graph families but failed a control on random graphs that had been fixed in advance, so they were not adopted.
- The available lower bounds were too weak to stop the search early in any tested decision.

This release makes no compiler performance claim.

## 5. Simulator and verification

[tce-sparse-sim](https://github.com/MykolaBulavkin/tce-sparse-sim) documents its limits in its README. In short:

- For short circuits simulated once, compilation dominates, and a plain dictionary simulator was faster on all accepted one-shot holdout circuits.
- It is not suitable for dense states.
- In its final benchmark 110 of 112 cells were accepted; the other two remain in the record as invalid.

In the [MQT Bench arithmetic check](https://github.com/MykolaBulavkin/tce-sparse-sim/blob/eb1db9b2bd286e5de277cd4d1e5cd9717acae690/examples/mqt_bench_arithmetic_check.py) 88 of 89 generated circuits were checked without a discrepancy. The 41-qubit HRS multiplier exceeded the simulator's limits. Checks on basis states cannot detect every relative phase.
