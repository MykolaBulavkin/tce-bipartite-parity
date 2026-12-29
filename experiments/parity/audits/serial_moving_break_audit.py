"""GF(2) audit of the serial moving break, written from the mathematical description.
Python stdlib only. Shares no code with parity_schedules.py. Depth is counted
in explicit disjoint layers, not the potentially smaller ASAP depth.
"""
from math import ceil
from itertools import chain


def prefix_layers(wires):
    if len(wires) < 2:
        return []
    first = list(zip(wires[::2], wires[1::2]))
    last = list(zip(wires[1::2], wires[2::2]))
    return [x for x in [first, *prefix_layers(wires[1::2]), last] if x]


def fold_layers(wires):
    layers = []
    while len(wires) > 1:
        layer = list(zip(wires[1::2], wires[::2]))
        layers.append(layer)
        wires = wires[::2]
    return layers, wires[0] if wires else None


def relocation(m, e, f):
    k = (f-e) % m
    assert k
    left, u = fold_layers([(e+i) % m for i in range(1, k)])
    right, v = fold_layers([(f+i) % m for i in range(1, m-k)])
    folds = [(left[i] if i < len(left) else []) +
             (right[i] if i < len(right) else [])
             for i in range(max(len(left), len(right)))]
    center = [[(e, f)]]
    if u is not None:
        center.append([(u, f)])
    center.append([(f, e)])
    if v is not None:
        center.append([(v, e)])
    r = int(u is not None) + int(v is not None)
    layers = folds + center + folds[::-1]
    assert sum(map(len, layers)) == 2*m - 2 - r
    assert len(layers) <= 2*(m-1).bit_length() + 4
    return layers


def apply(labels, layers):
    for layer in layers:
        touched = list(chain.from_iterable(layer))
        assert len(touched) == len(set(touched))
        for c, t in layer:
            labels[t] ^= labels[c]


def state(m, e):
    return [1 << i if i == e else (1 << i) ^ (1 << ((i-1) % m))
            for i in range(m)]


def audit(m, l):
    assert 1 <= l <= m//2
    original = [1 << i for i in range(2*m)]
    labels = original.copy()
    depth = count = 0
    def emit(layers):
        nonlocal depth, count
        apply(labels, layers)
        depth += len(layers)
        count += sum(map(len, layers))
    def prefix(e):
        return prefix_layers([(e+i) % m for i in range(m)])
    emit([[(j, m+j) for j in range(m)]])
    e = l
    emit(prefix(e)[::-1])
    assert labels[:m] == state(m, e)
    visits = [{j} for j in range(m)]
    previous = list(range(m))
    for t in range(1, m+l):
        f = (ceil(t/l)*l) % m if t < m else l-1
        if f != e:
            emit(relocation(m, e, f))
            e = f
            assert labels[:m] == state(m, e)
        layer, expected = [], []
        for j in range(m):
            threshold = l if j < l else m+l
            early, late = j+t, j+t-l
            hits = [x for x, ok in [(early, early < threshold),
                                    (late, late >= threshold)]
                    if ok and j < x < j+m]
            assert len(hits) <= 1
            if hits:
                i = hits[0] % m
                assert i != e and i == (previous[j]+1) % m
                layer.append((i, m+j))
                expected.append((i, j))
        assert layer
        emit([layer])
        for i, j in expected:
            assert labels[m+j] == (1 << i) ^ (1 << (m+j))
            assert i not in visits[j]
            visits[j].add(i)
            previous[j] = i
    emit(prefix(e))
    emit([[((j-1) % m, m+j) for j in range(m)]])
    assert labels == original and all(len(v) == m for v in visits)
    L = (m-1).bit_length()
    K = ceil((m-1)/l)
    F = sum(map(len, prefix(0)))
    assert depth <= m+l+1+4*L+K*(2*L+4)
    assert count <= m*(m+1)+2*F+2*m*K
    return depth, count


if __name__ == '__main__':
    relocations = empty = 0
    for m in range(2, 17):
        for e in range(m):
            for f in range(m):
                if e == f:
                    continue
                labels = state(m, e)
                apply(labels, relocation(m, e, f))
                assert labels == state(m, f)
                relocations += 1
                empty += (f-e) % m in (1, m-1)
    cases = short = 0
    for m in range(2, 33):
        for l in range(1, m//2+1):
            audit(m, l)
            cases += 1
            short += (m-1) % l != 0
    print(f'RELOCATION_OK {relocations}; cases_with_empty_sum={empty}')
    print(f'TIMETABLE_OK {cases}; short_pre_final_batch={short}')
    for m, l in [(37, 9), (64, 31), (128, 43)]:
        print(f'SELECTED_OK m={m} l={l} depth,count={audit(m,l)}')
    print('INDEPENDENT_MOVING_BREAK_AUDIT_COMPLETE')
