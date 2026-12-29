"""Full operators with random angles for m = 2, 3, 4 (needs qiskit; run on 2.6.3)."""
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator
import parity_schedules as ps

def circuit(g, m, n, th):
    q = QuantumCircuit(n); L = [1 << i for i in range(2*m)] + [0]*(n-2*m); done = set()
    for c, t in g:
        q.cx(c, t); L[t] ^= L[c]; x = L[t]; a, b = x & ((1 << m)-1), x >> m
        if a.bit_count() == 1 and b.bit_count() == 1 and x not in done:
            done.add(x); q.p(th[a.bit_length()-1, b.bit_length()-1], t)
    return q

rng = np.random.default_rng(20261229); worst = 0
for m in (2, 3, 4):
    th = rng.uniform(-np.pi, np.pi, (m, m)); N = 1 << (2*m)
    want = np.array([np.exp(1j*sum(th[i, j] for i in range(m) for j in range(m)
                                  if (s >> i & 1) != (s >> (m+j) & 1))) for s in range(N)])
    cases = [(ps.direct(m), 2*m), (ps.cyclic(m), 2*m+1), (ps.batching(m), 2*m)]
    cases += [(ps.moving(m, l), 2*m) for l in range(1, m//2+1)]
    for g, n in cases:
        U = Operator(circuit(g, m, n, th)).data[:, :N]
        W = np.zeros_like(U); W[np.arange(N), np.arange(N)] = want
        worst = max(worst, abs(U-W).max())
assert worst < 1e-12
print("UNITARY_CHECK_COMPLETE largest deviation %.1e" % worst)
