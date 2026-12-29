"""Finite checks of the cyclic-difference window lemma (not circuit synthesis).
The read traces relax all constraints on B: an idle A wire holding a needed
label may be read. The lower bound is analytical; these checks are not proof.
Python 3.10+, standard library only.
"""
from collections import deque
from itertools import permutations
from random import Random


def min_relocation(m):
    start = tuple(1 << i for i in range(m))
    want = (1 << m) - 2
    queue = deque([(start, 0)])
    seen = {start}
    while queue:
        rows, n = queue.popleft()
        if rows[0] == want and rows[1] & 1 and rows[2:] == start[2:]:
            return n
        for c, t in permutations(range(m), 2):
            out = list(rows)
            out[t] ^= out[c]
            out = tuple(out)
            if out not in seen:
                seen.add(out)
                queue.append((out, n+1))
    raise AssertionError('no relocation')


def trace(m, seed):
    rng = Random(seed)
    d = [(1 << i) ^ (1 << ((i-1) % m)) for i in range(m)]
    e = 0
    rows = [1, *d[1:]]
    history = []

    def layer(gates):
        used = [i for gate in gates for i in gate]
        assert len(used) == len(set(used))
        present_fixed = {i for i in range(m) if rows[i] == d[i]}
        present_free = {d.index(x) for x in rows if x in d}
        read_fixed = {i for i in present_fixed if i not in used}
        read_free = {d.index(x) for i, x in enumerate(rows)
                     if i not in used and x in d}
        history.append((len(gates), present_fixed, present_free,
                        read_fixed, read_free))
        for c, t in gates:
            rows[t] ^= rows[c]

    # Restore exact steady states with arbitrary z, but allow temporary
    # multi-hole bases and moving/permuted labels in each random detour.
    for _ in range(m+3):
        layer([])
        wires = list(range(m))
        rng.shuffle(wires)
        detour = list(zip(wires[::2], wires[1::2]))
        layer(detour)
        layer([])
        layer(detour)
        layer([])
        f = rng.choice([i for i in range(m) if i != e])
        z = rows[e]
        layer([(e, f)])
        layer([(f, e)])
        others = [i for i in range(m) if i not in (e, f)]
        rng.shuffle(others)
        for x in others:
            layer([(x, e)])
        assert rows[f] == z ^ d[f]
        assert all(rows[i] == d[i] for i in range(m) if i != f)
        e = f
        layer([])
    return history


def audit(m, h, fixed):
    # All possible starting rounds and shortest windows reading every d_i.
    W = len(h)
    p, r, factor = (1, 3, 1) if fixed else (2, 4, 2)
    checked = 0
    for start in range(W):
        union = set()
        g = 0
        for end in range(start, W):
            row = h[end]
            g += row[0]
            union.update(row[r])
            if len(union) == m:
                present = len(h[start][p])
                assert g >= present - int(not fixed and present == m-1)
                checked += 1
                break
    # Specialize the sliding-window count to at least m-1 reads of each d_i.
    reads = [sum(i in row[r] for row in h) for i in range(m)]
    if min(reads) < m-1:
        return checked, 0
    H = W-(m-1)
    G = sum(row[0] for row in h)
    assert sum(m-len(row[p]) for row in h) <= m*H
    assert 2*G <= m*H
    gsum = 0
    for start in range(m-1):
        window = h[start:start+H+1]
        assert len(window) == H+1
        assert len(set().union(*(row[r] for row in window))) == m
        g = sum(row[0] for row in window)
        present = len(h[start][p])
        assert g >= present - int(not fixed and present == m-1)
        gsum += g
    assert gsum <= (H+1)*G
    assert H*(H+1)*factor >= 2*(m-1-H)
    assert (H+1)*(H+2) >= 2*m
    return checked, 1


def main():
    for m in range(2, 5):
        n = min_relocation(m)
        assert n == m
        print(f'EXACT_RELOCATION m={m} CX={n}')
    totals = {True: [0, 0], False: [0, 0]}
    for m in range(3, 17):
        for seed in range(12):
            h = trace(m, seed)
            for fixed in totals:
                windows, histories = audit(m, h, fixed)
                totals[fixed][0] += windows
                totals[fixed][1] += histories
    for fixed, (windows, histories) in totals.items():
        print(f'WINDOW_CHECK fixed={fixed}: {windows} full-read windows, '
              f'{histories} traces with >=m-1 reads per difference')
    print('WINDOW_BOUND_CHECK_COMPLETE')


if __name__ == '__main__':
    main()
