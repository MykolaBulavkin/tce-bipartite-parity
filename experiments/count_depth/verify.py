"""Finite checks for "Count-depth-ancilla trade-offs in complete bipartite parity networks", Sections 3-6.

Python 3.9+, standard library only, under a minute.  Run: python3 verify.py [--csv FILE]
Labels are integers used as bit masks over GF(2).  Wires 0..p-1 are the hubs, p..p+r-1 the leaves,
further wires clean ancillas.  The checks test the circuits of the paper and the steps of the
proofs on explicit circuits; they do not replace the proofs.
"""
import random
import sys
from collections import Counter, defaultdict

rnd = random.Random(20261231)
on_leaf_wire = [0]   # circuits in which an extra label sits on a leaf wire after layer beta


def rank(vecs):
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h not in basis:
                basis[h] = v
                break
            v ^= basis[h]
    return len(basis)


def run(n, gates):
    """Return a list of steps (control label, target before, target after, control wire, target wire)."""
    w = [1 << i for i in range(n)]
    steps = []
    for c, t in gates:
        assert c != t
        a = w[t]
        w[t] ^= w[c]
        steps.append((w[c], a, w[t], c, t))
    assert w == [1 << i for i in range(n)], "not restored"
    return steps


def ceil_div(a, b):
    return -((-a) // b)


def pw(v):
    return bin(v).count("1")


def check_kqr(trials):
    """Theorem on K_{p,r}: count, the amortised inequality and the count-depth bound."""
    for q in range(1, 21):
        for r in range(q, 21):
            B = range(q, q + r)
            enc = [(i - 1, i) for i in range(q - 1, 0, -1)]
            g = [(0, b) for b in B] + enc + [(i, b) for i in range(1, q) for b in B] + enc[::-1] + [(q - 1, b) for b in B]
            req = {1 << a | 1 << b for a in range(q) for b in B}
            steps = run(q + r, g)
            assert req <= {s[2] for s in steps} and len(g) == q * r + r + 2 * q - 2
    tight = three = tested = 0
    for _ in range(trials):
        q = rnd.randint(2, 4)
        r = rnd.randint(q, 6)
        anc = rnd.randint(0, 2)
        n = q + r
        N = n + anc
        req = {1 << a | 1 << b for a in range(q) for b in range(q, n)}
        # A random conjugated prefix, then cover what is missing by conjugated paths or single edges.
        gates = []
        for _ in range(rnd.randint(0, 3)):
            pre = [tuple(rnd.sample(range(N), 2)) for _ in range(rnd.randint(1, 4))]
            gates += pre + pre[::-1]
        order = list(range(q))
        rnd.shuffle(order)
        if rnd.random() < 0.8:
            B = list(range(q, n))
            rnd.shuffle(B)
            cut = rnd.choice([r, r, rnd.randint(1, r)])
            enc = [(order[i - 1], order[i]) for i in range(q - 1, 0, -1)]
            core = [(order[0], b) for b in B[:cut]] + enc
            core += [(order[i], b) for i in range(1, q) for b in B[:cut]]
            core += enc[::-1] + [(order[-1], b) for b in B[:cut]]
            core += [(a, b) for b in B[cut:] for a in range(q) for _ in (0, 1)]
        else:
            core = [(a, b) for a in range(q) for b in range(q, n) for _ in (0, 1)]
        k = rnd.randint(0, len(core))
        ins = []
        if rnd.random() < 0.5:
            ins = [tuple(rnd.sample(range(N), 2)) for _ in range(rnd.randint(1, 3))]
        gates += core[:k] + ins + ins[::-1] + core[k:]
        w = [1 << i for i in range(n)] + [0] * anc
        start = w[:]
        origin, marked, seen, out = {}, set(), set(), []
        J = L = 0
        uses = Counter()
        clock = [0] * N
        for i, (c, t) in enumerate(gates):
            old = w[t]
            w[t] ^= w[c]
            new = w[t]
            first = new in req and new not in seen
            seen.add(new)
            if first:
                marked.add(i)
            before = origin.get(t) in marked
            if before and first:
                J += 1
                uses[origin[c]] += 1
            if not before and not first:
                L += 1
            clock[c] = clock[t] = max(clock[c], clock[t]) + 1
            out.append((old, w[c], new, before, origin.get(c)))
            origin[t] = i
        assert w == start and req <= seen
        C, D = len(gates), max(clock)
        s = C - q * r - (q + r - 1)
        K = [i for i, o in enumerate(out) if o[2] and pw(o[2]) % 2 == 0 and o[2] not in req]
        assert len(K) <= s and J - L == (q - 1) * (r - 1) - s and set(uses) <= set(K)
        if r >= 4:
            assert J <= (r - 1) * len(K) + L
        assert J <= (D - 3) * len(K) + L
        # Case (iii): charges to unbalanced four-labels.
        ch = Counter(o[4] for i, o in enumerate(out) if i in K and pw(o[2]) == 2 and o[3] and o[1] not in req)
        for c, m in ch.items():
            assert pw(out[c][2]) == 4 and c in K and uses[c] == 0 and m <= 3
            three += 1
        assert s >= q - 1 and (D - 2) * s >= (q - 1) * (r - 1)
        tight += s == q - 1
        tested += 1
    print(f"K_(p,r): {tested} random circuits, {tight} at the minimum count, {three} charged four-labels; path circuits p<=r<=20")


def streamed(r):
    """Layers of the schedule in the theorem on K_{2,r}; wires 0,1 are the hubs."""
    p, k = (r - 2) // 2, (r - 1) // 2
    X, Y = list(range(2, 2 + p)), list(range(2 + p, 2 + p + k))
    layers = [[(0, X[i]), (1, Y[i])] for i in (0, 1)] + [[(0, 1)]]
    for Z, leaf in ((X, r), (Y, r + 1)):
        layers += [[(0, Z[i]), (1, Z[i - 2])] for i in range(2, len(Z))]
        layers += [[(leaf, 0), (1, Z[-2])], [(1, 0)], [(leaf, 0), (1, Z[-1])]]
    layers.append([(0, 1)])
    layers += [([(1, X[i])] if i < p else []) + [(0, Y[i])] for i in range(k)]
    return layers


def layered(n, gates):
    clock, layers = [0] * n, []
    for c, t in gates:
        d = clock[c] = clock[t] = max(clock[c], clock[t]) + 1
        if d > len(layers):
            layers.append([])
        layers[d - 1].append((c, t))
    return layers


def audit_k2r(r, layers):
    """Every step of the lower-bound proof for one circuit with 3r+2 gates."""
    n = r + 2
    unit = [1 << i for i in range(n)]
    leaf = {1 << h | 1 << j: j for h in (0, 1) for j in range(2, n)}
    D = len(layers)
    assert sum(map(len, layers)) == 3 * r + 2
    odd = lambda x: pw(x) % 2 == 1
    w, states, ev, made = unit[:], [], [], Counter()
    for i, lay in enumerate(layers, 1):
        assert len({x for g in lay for x in g}) == 2 * len(lay)
        # The gate creating delta comes last in its layer, the one ending it first.
        key = {g: (1 if w[g[0]] ^ w[g[1]] == 3 else -1 if w[g[1]] == 3 else 0) for g in lay}
        for c, t in sorted(lay, key=key.get):
            old, ctl = w[t], w[c]
            w[t] = old ^ ctl
            ev.append((i, c, t, old, ctl, w[t]))
            states.append(w[:])
            if not odd(w[t]):
                made[w[t]] += 1
    assert w == unit and made == Counter(list(leaf) + [3])
    births = [e for e in ev if odd(e[3])]
    deaths = [e for e in ev if odd(e[5])]
    assert len(births) == len(deaths) == r + 1 and all(odd(e[4]) for e in births + deaths)
    assert all(not odd(e[3]) for e in deaths)
    x0 = next(k for k, e in enumerate(ev) if e[5] == 3)
    x1 = next(k for k, e in enumerate(ev) if e[3] == 3)
    t0, t1 = ev[x0][0], ev[x1][0]
    beta, gamma = int(odd(ev[x0][3])), int(odd(ev[x1][5]))
    flips = [e for e in ev if e[4] == 3]
    assert len(flips) == r - 2 + beta + gamma and len({e[0] for e in flips}) == len(flips)
    assert all(t0 < e[0] < t1 for e in flips)
    assert all(e[0] > t0 for e in deaths) and all(e[0] < t1 for e in births)
    # Lemma on frozen leaves, and one live interval per leaf.
    live = [{leaf[x] for x in st if x in leaf} for st in states]
    for st, lv in zip(states, live):
        assert all(st[j] == unit[j] for j in range(2, n) if j not in lv)
    for j in range(2, n):
        at = [k for k, lv in enumerate(live) if j in lv]
        assert at == list(range(at[0], at[-1] + 1))
    # Lemma on the hub wires.
    d = ev[x0][2]
    assert d in (0, 1) and ev[x1][2] == d
    a = 1 - d
    mixed = False
    for st in states[x0:x1]:
        assert st[d] == 3
        assert all(st[j] == unit[j] or leaf.get(st[j]) == j for j in range(2, n))
        assert pw(st[a] & 3) == 1 and (odd(st[a]) or st[a] in leaf)
        mixed |= odd(st[a]) and pw(st[a]) > 1
    assert states[x0][a] & 3 == states[x1 - 1][a] & 3 == unit[a]
    inner = [e for e in births + deaths if t0 < e[0] < t1]
    assert all(a in e[1:3] for e in inner)
    v = sum(e[2] == a for e in flips)
    assert v % 2 == 0
    # Workload of the three groups of layers.
    Nm, Np, mid = t0 - 1, D - t1, t1 - t0 - 1
    early = [e for e in births if e[0] <= t0 and e[5] != 3]
    late = [e for e in deaths if e[0] >= t1 and e[3] != 3]
    assert len(early) <= 2 * Nm and len(late) <= 2 * Np and len(inner) <= mid - v
    assert len(early) + len(late) + len(inner) == 2 * r + 2 - beta - gamma
    assert 2 * D >= 3 * r + 4 + v
    if v == 0:
        assert Nm + Np >= r and D >= 2 * r + beta + gamma
    assert D >= (3 * r + 1) // 2 + 3
    return beta, gamma, v, mixed


def bridge5():
    """Depth 11 for r = 5; wires a = 0, a' = 1, y1..y3 = 2..4, sigma = 5, tau = 6."""
    a, b, y1, y2, y3, s, t = range(7)
    return [[(b, y1), (s, a)], [(b, y2)], [(b, y3)], [(s, b)], [(a, b)], [(b, y1), (s, a)], [(b, y2), (a, t)],
            [(b, y3), (a, y1)], [(t, b), (a, y2)], [(a, t)], [(t, b), (a, y3)]]


def check_k2r(trials):
    assert len(bridge5()) == 11
    audit_k2r(5, bridge5())
    for r in range(6, 301):
        layers = streamed(r)
        assert len(layers) == (3 * r + 1) // 2 + 3
        audit_k2r(r, layers)
    seen, zero, mix = Counter(), 0, 0
    for _ in range(trials):
        r = rnd.randint(5, 12)
        beta, gamma = rnd.randint(0, 1), rnd.randint(0, 1)
        P = list(range(2, r + 2))
        rnd.shuffle(P)
        g = []
        if beta:
            g = [(1, 0)]
        else:
            x = P.pop()
            g = [(x, 0), (x, 1), (1, 0), (x, 1)]
        y = None if gamma else P.pop()
        late = []  # leaves that now hold (raw hub) + leaf
        while P:
            kind = rnd.random()
            if kind < 0.35 and len(P) >= 2:       # two leaves on the bus wire 1
                x, z = P.pop(), P.pop()
                g += [(x, 1), (0, 1), (z, 1), (x, 1), (0, 1), (z, 1)]
            elif kind < 0.5:                      # one leaf switches the raw hub on wire 1
                x = P.pop()
                g += [(x, 1), (0, 1), (x, 1)]
            else:                                 # an ordinary leaf on its own wire
                x = P.pop()
                g += [(1, x), (0, x)]
                late.append(x)
        # State now: wire 1 holds a raw hub; find it and finish.
        w = [1 << i for i in range(r + 2)]
        for c, t in g:
            w[t] ^= w[c]
        raw = w[1]
        rest = [x for x in late if w[x] ^ (1 << x) == raw]
        other = [x for x in late if x not in rest]
        g += [(1, x) for x in rest]
        if raw != 2:
            continue
        if gamma:
            g += [(1, 0)]
        else:
            g += [(1, y), (y, 0), (1, y), (y, 0)]
        g += [(0, x) for x in other]
        if rnd.random() < 0.5:
            g = g[::-1]
        for _ in range(rnd.randint(0, 60)):       # exchange commuting neighbours
            k = rnd.randrange(len(g) - 1)
            (c1, t1), (c2, t2) = g[k], g[k + 1]
            if c1 != t2 and c2 != t1 and t1 != t2:
                g[k], g[k + 1] = g[k + 1], g[k]
        b, d, flips, mixed = audit_k2r(r, layered(r + 2, g))
        seen[b, d] += 1
        zero += flips == 0
        mix += mixed
    assert len(seen) == 4
    print(f"K_(2,r): schedules for 5<=r<=300; proof audited on {sum(seen.values())} circuits {dict(seen)}, {zero} with v=0, {mix} with a mixed odd label")


def pipeline(controls, leaves):
    """Leaf number i meets control number j in layer i + j."""
    out = [[] for _ in range(len(leaves) + len(controls) - 1)] if leaves and controls else []
    for i, x in enumerate(leaves):
        for j, c in enumerate(controls):
            out[i + j].append((c, x))
    return out


def merge(*parts):
    return [[g for p in parts if i < len(p) for g in p[i]] for i in range(max(map(len, parts)))]


def visit(w, x, ds):
    """Wire w absorbs leaf x, the differences ds, and leaf x again."""
    return [[(x, w)]] + [[(d, w)] for d in ds] + [[(x, w)]]


def min_stream(p, r):
    """Count minimum, depth ceil(3r/2)+4p-3; hubs are wires 0..p-1."""
    enc = [[(i - 1, i)] for i in range(p - 1, 0, -1)]
    S, T, X = p, p + 1, list(range(p + 2, p + r))
    X, Y = X[:(r - 2) // 2], X[(r - 2) // 2:]
    up = list(range(1, p))
    out = enc[:]
    for Z, leaf, ds in ((X, S, up), (Y, T, up[::-1])):
        part = pipeline([0] + ds, Z)
        v = visit(0, leaf, ds)
        part += [[] for _ in range(len(Z) + len(v) - len(part))]
        for i, g in enumerate(v):
            part[len(Z) + i] += g
        out += part
    return out + enc[::-1] + merge([[(p - 1, x)] for x in X], [[(0, y)] for y in Y])


def one_ancilla(p, r):
    """Two gates above the minimum, one clean ancilla (wire p+r), depth r+p+2ceil(p/2)+2."""
    c, z = p // 2, p + r
    left = [[(i - 1, i)] for i in range(c - 1, 0, -1)]
    right = [[(i + 1, i)] for i in range(c, p - 1)]
    enc = [[(c - 1, z)], [(c, z)]] + [x for x in merge(left, right) if x]
    ctr = [0] + list(range(1, c)) + [z] + list(range(c, p))
    return enc + pipeline(ctr, list(range(p, p + r))) + enc[::-1]


def no_ancilla(p, r):
    """Two gates above the minimum, no ancilla, p >= 3, depth 4ceil((r-5)/3)+10p."""
    s, x1, x2, y, z = range(p, p + 5)
    F, G, H = (list(range(p + 5 + i, p + r, 3)) for i in range(3))
    e, back = p - 1, list(range(p - 2, 0, -1))
    up = list(range(p - 1))
    out = [[(i + 1, i)] for i in range(1, p - 1)]
    out += merge(pipeline([0], F), pipeline([e] + back, G))
    out += [[(s, 0)], [(e, s)]] + [[(i, s)] for i in back] + [[(s, 0)]]
    out += merge(pipeline([0], G), pipeline([e] + back, H))
    out += visit(e, x1, up[::-1])
    out += merge(pipeline(up, F), pipeline([e], G))
    out += visit(e, x2, up) + [[(e, e - 1)]]
    out += visit(e - 1, y, up[:-1][::-1])
    out += merge(pipeline([0, e - 1], H), pipeline([e], F))
    out += visit(e - 1, z, up[:-1])
    out += [[(e, y)], [(e, y)], [(e, z)], [(e, z)]]
    return out + [[(i + 1, i)] for i in range(p - 3, -1, -1)] + [[(1, s)]]


def trace(p, r, anc, layers):
    """Events (layer, control, target, old, control label, new) and labels before each layer."""
    n = p + r
    w = [1 << i for i in range(n)] + [0] * anc
    start, ev, cuts = w[:], [], []
    for i, lay in enumerate(layers, 1):
        assert lay and len({x for g in lay for x in g}) == 2 * len(lay)
        cuts.append(w[:])
        for c, t in lay:
            ev.append((i, c, t, w[t], w[c], w[t] ^ w[c]))
            w[t] ^= w[c]
    cuts.append(w[:])
    assert w == start
    assert {1 << a | 1 << b for a in range(p) for b in range(p, n)} <= {e[5] for e in ev}
    return ev, cuts


def audit_fixed_p(p, r, layers):
    """Every step of the lower bound for K_{p,r}, p >= 3, r >= 2p+1, at the minimum count."""
    ev, cuts = trace(p, r, 0, layers)
    n, D, A = p + r, len(layers), (1 << p) - 1
    assert p >= 3 and r >= 2 * p + 1 and len(ev) == p * r + r + 2 * p - 2
    odd = lambda x: pw(x) % 2 == 1
    req = {1 << a | 1 << b for a in range(p) for b in range(p, n)}
    evens = Counter(e[5] for e in ev if not odd(e[5]))
    extra = set(evens) - req
    assert set(evens.values()) == {1} and len(extra) == p - 1
    assert all(x & A == x and pw(x) == 2 for x in extra)
    births = [e for e in ev if odd(e[3]) and odd(e[4])]
    deaths = [e for e in ev if odd(e[5])]
    assert len(births) == len(deaths) == n - 1 == rank([e[5] for e in births])
    assert not any(odd(e[3]) for e in deaths)
    flips = defaultdict(list)
    for e in ev:
        if e[3] in req and e[5] in req:
            assert e[4] in extra
            flips[(e[3] & ~A)].append(e)
    full = [j for j in range(p, n) if len(flips[1 << j]) == p - 1]
    N = r - 2 * (p - 1)
    assert len(full) >= N
    made = {e[5]: e[0] for e in ev if e[5] in extra}
    gone = {e[3]: e[0] for e in ev if e[3] in extra}
    for j in full:
        assert {e[4] for e in flips[1 << j]} == extra
    assert all(gone[x] - made[x] - 1 >= N for x in extra)
    deg = Counter(i for x in extra for i in range(p) if x >> i & 1)
    ends = {1 << i for i in deg if deg[i] == 1}
    assert len(ends) == 2 and max(deg.values()) <= 2
    # Frozen leaf wires.
    for j in range(p, n):
        ts = [e[0] for e in ev if e[5] in req and e[5] >> j & 1]
        te = [e[0] for e in ev if e[3] in req and e[3] >> j & 1]
        for e in ev:
            if e[2] == j:
                assert min(ts) <= e[0] <= max(te)
    # Births per leaf and the single requirement between beta and eta.
    for j in range(p, n):
        b = sum(e[5] in req and e[5] >> j & 1 for e in births)
        q = sum(e[3] in req and e[5] in extra and e[3] >> j & 1 for e in ev)
        assert b == q + 1
    beta, eta = max(made.values()), min(gone.values())
    if beta >= eta:
        assert D >= 2 * N
        return None
    for t in range(beta, eta):
        cnt = Counter(x & ~A for x in cuts[t] if x in req)
        assert all(v == 1 for v in cnt.values())
    # Events of ordinary leaves.
    per = defaultdict(list)
    for j in full:
        mine = [e for e in ev if (e[5] in req and e[5] >> j & 1) or (e[3] in req and e[3] >> j & 1)]
        b, d = mine[0], mine[-1]
        assert len(mine) == p + 1 and b in births and d in deaths
        for e, birth in ((b, True), (d, False)):
            i, c, t, old, ctl, new = e
            row = cuts[i - 1]
            if birth:
                assert row[j] == 1 << j
                S = {c, t} ^ {j}
            elif t == j:
                S = {c}
            else:
                assert row[j] == cuts[i][j] == 1 << j
                S = {t, j}
            v = 0
            for x in S:
                v ^= row[x]
            assert v in ends
            per[i].append((v, S))
    double = []
    for i, es in per.items():
        assert len(es) <= 2
        if len(es) == 2:
            assert es[0][0] != es[1][0]
            assert any(odd(cuts[i - 1][x]) for x in es[0][1] ^ es[1][1])
            for row in (cuts[i - 1], cuts[i]):
                E = [x for x in row if not odd(x)]
                assert rank(E + [sum(ends)]) == rank(E) + 1
            assert i < beta or i > eta
            double.append(i)
    t1 = max([i for i in double if i < beta], default=0)
    t2 = min([i for i in double if i > eta], default=D + 1)
    assert not any(e[0] <= t1 for e in deaths) and not any(e[0] >= t2 for e in births)
    good = [x for x in extra if made[x] >= t1 and gone[x] <= t2]
    assert good and t2 - t1 - 1 >= N and 2 * D >= 3 * N
    # The assignment of hub wires used in the proof.
    row, used = cuts[beta], []
    on_leaf_wire[0] += any(row.index(x) >= p for x in extra)
    for x in extra:
        w = row.index(x)
        if w >= p:
            w = next(i for i, y in enumerate(row) if y in req and y >> w & 1)
        assert w < p
        used.append(w)
        if made[x] < t1 or gone[x] > t2:
            assert 1 << w not in ends
    assert len(set(used)) == p - 1
    return len(double), t1 > 0 and t2 <= D


def audit_budget(p, r, anc, layers):
    """Steps of the workload bound for circuits above the minimum count."""
    layers = [x for x in layers if x]
    ev, cuts = trace(p, r, anc, layers)
    n, A = p + r, (1 << p) - 1
    req = {1 << a | 1 << b for a in range(p) for b in range(p, n)}
    odd = lambda x: pw(x) % 2 == 1
    assert all(e[4] for e in ev)
    s, k = len(ev) - p * r - (n - 1), len(ev) - (p * r + r + 2 * p - 2)
    e_used = sum(any(c[n + i] for c in cuts) for i in range(anc))
    if k >= 1 and r >= 2 * p + k + 1:
        assert e_used <= k - 1
    repeated = {v for v, m in Counter(e[5] for e in ev if e[5] in req).items() if m > 1}

    def excluded(evs):
        """Leaves removed by the two exclusion rules, for a circuit given by its events."""
        first, one, two = {}, set(), set()
        for e in evs:
            if not odd(e[5]):
                for j in range(p, n):
                    if e[5] >> j & 1:
                        first.setdefault(j, e[0])
                        if first[j] == e[0] and e[5] not in req:
                            one.add(j)
        for j in range(p, n):
            t = min(e[0] for e in evs if e[5] in req and e[5] >> j & 1)
            if any(e[2] == j and (e[0] < t or e[0] == t and not (e[5] in req and e[5] >> j & 1)) for e in evs):
                two.add(j)
        assert len(one) <= 2 * s and len(two - one) <= s + len(one) + len(bad0)
        return one, two

    # Complete leaves: all first occurrences consecutive on one wire.
    seen, org, marked, nxt = set(), {}, {}, Counter()
    chain = defaultdict(list)
    for i, e in enumerate(ev):
        f = e[5] in req and e[5] not in seen
        seen.add(e[5])
        if f and org.get(e[2]) in marked and e[4] & A == e[4]:
            nxt[e[5] & ~A] += 1
        if f:
            marked[i] = e[5]
            chain[e[5] & ~A].append(i)
        org[e[2]] = i
    incomplete = {j for j in range(p, n) if nxt[1 << j] < p - 1}
    assert len(incomplete) <= (p - 1) + (p + 1) * s
    bad0 = {j for j in range(p, n) if any(v >> j & 1 for v in repeated)}
    assert len(bad0) <= s
    D = len(layers)
    back = [(D + 1 - i, c, t, new, ctl, old) for i, c, t, old, ctl, new in reversed(ev)]
    f1, f2 = excluded(ev)
    b1, b2 = excluded(back)
    bad = incomplete | bad0 | f1 | b1
    assert len(f2 - bad) <= s and len(b2 - bad) <= s
    good = [j for j in range(p, n) if j not in bad | f2 | b2]
    assert len(good) >= r - (p - 1) - (p + 8) * s
    per = defaultdict(list)
    for j in good:
        mine = [e for e in ev if (e[5] in req and e[5] >> j & 1) or (e[3] in req and e[3] >> j & 1)]
        assert len(mine) == p + 1 and len({e[0] for e in mine}) == p + 1
        for m, (i, c, t, old, ctl, new) in enumerate(mine):
            row = cuts[i - 1]
            if m == 0:
                assert odd(old) and odd(ctl) and row[j] == 1 << j
                S = {c, t} ^ {j}
            elif m < p:
                S = {c}
            else:
                assert odd(ctl) and cuts[i][j] == 1 << j
                S = {c} if t == j else {t, j}
            v = 0
            for x in S:
                v ^= row[x]
            assert v and v & A == v
            per[i].append(sum(1 << x for x in S))
    for rows in per.values():
        assert rank(rows) == len(rows) <= p + e_used
    assert (p + 1) * len(good) <= (p + e_used) * D
    return len(good)


def random_minimum(p, r):
    """A random circuit for K_{p,r} at the minimum count, varied in encoding, pipelines and visits."""
    P = list(range(p, p + r))
    rnd.shuffle(P)
    up = list(range(1, p))

    def encoding(leaf):
        """Gates, and the wire of each path edge; wire 0 keeps hub 0."""
        if leaf is None:
            return [(i - 1, i) for i in range(p - 1, 0, -1)], {i: i for i in up}
        g = [(i + 1, i) for i in range(1, p - 1)]
        g += [(leaf, p - 1)] + [(i, p - 1) for i in range(p - 2, 0, -1)]
        return g + [(0, leaf), (leaf, p - 1), (0, leaf)], {**{i + 1: i for i in range(1, p - 1)}, 1: p - 1}

    s = P.pop() if rnd.random() < 0.6 else None
    t = s is not None and P.pop() or None
    enc, pos = encoding(s)
    dec = encoding(t)[0][::-1]
    asc = [pos[i] for i in up]
    nF, nL = rnd.randint(0, len(P) // 2), rnd.randint(0, len(P) // 2)
    pre = [(x, rnd.randint(0, 1)) for x in P[:nF]]
    g = [((0, p - 1)[h], x) for x, h in pre] + enc
    hold = []              # (leaf, end whose raw label clears it)
    at = 0                 # end carried by wire 0
    jobs = [("flip", x, h) for x, h in pre] + [("new", x, None) for x in P[nF:]]
    rnd.shuffle(jobs)
    for kind, x, h in jobs:
        if kind == "new" and rnd.random() < 0.35:
            g += [(x, 0)] + [(d, 0) for d in (asc if at == 0 else asc[::-1])] + [(x, 0)]
            at ^= 1
            for y, e in [q for q in hold if q[1] == at]:
                if rnd.random() < 0.6:
                    g.append((0, y))
                    hold.remove((y, e))
            continue
        if kind == "new":
            h = at
            g.append((0, x))
        g += [(d, x) for d in (asc if h == 0 else asc[::-1])]
        hold.append((x, h ^ 1))
    if at:
        return None
    g += dec + [((0, p - 1)[e], y) for y, e in hold]
    if rnd.random() < 0.5:
        g = g[::-1]
    for _ in range(rnd.randint(0, 200)):
        k = rnd.randrange(len(g) - 1)
        (c1, t1), (c2, t2) = g[k], g[k + 1]
        if c1 != t2 and c2 != t1 and t1 != t2:
            g[k], g[k + 1] = g[k + 1], g[k]
    return g


def check_fixed_p(trials):
    """Theorems on K_{p,r} for a fixed number p of hubs."""
    for p in range(2, 8):
        for r in list(range(max(p, 4), 41)) + [120]:
            base = p * r + r + 2 * p - 2
            a = min_stream(p, r)
            assert len(a) <= ceil_div(3 * r, 2) + 4 * p - 3 and sum(map(len, a)) == base
            trace(p, r, 0, a)
            if p >= 3 and r >= 2 * p + 1:
                audit_fixed_p(p, r, a)
            b = one_ancilla(p, r)
            assert len(b) <= r + p + 2 * ceil_div(p, 2) + 2 and sum(map(len, b)) == base + 2
            trace(p, r, 1, b)
            if r <= 20 or r == 120:
                audit_budget(p, r, 1, b)
            if p >= 3 and r >= 5:
                c = no_ancilla(p, r)
                assert len(c) <= 4 * ceil_div(r - 5, 3) + 10 * p and sum(map(len, c)) == base + 2
                trace(p, r, 0, c)
                if r <= 20 or r == 120:
                    audit_budget(p, r, 0, c)
    tested = short = doubles = both = 0
    for _ in range(trials):
        p = rnd.randint(3, 5)
        r = rnd.randint(2 * p + 1, 2 * p + 14)
        g = random_minimum(p, r)
        if g is None:
            continue
        res = audit_fixed_p(p, r, layered(p + r, g))
        tested += 1
        if res:
            short += 1
            doubles += res[0]
            both += res[1]
    loose = nonempty = useful = 0
    for _ in range(trials):
        p = rnd.randint(2, 4)
        r = rnd.choice([rnd.randint(2 * p + 4, 20), rnd.randint(30, 60)])
        anc = rnd.randint(0, 2)
        g = None
        while g is None:
            g = random_minimum(p, r)
        for _ in range(rnd.randint(1, 2)):       # insert a conjugated gate sequence
            i = rnd.randrange(len(g) + 1)
            x = [tuple(rnd.sample(range(p + r + anc), 2)) for _ in range(rnd.randint(1, 2))]
            g = g[:i] + x + x[::-1] + g[i:]
        w, h = [1 << i for i in range(p + r)] + [0] * anc, []
        for c, t in g:                           # drop gates whose control label is 0
            if w[c]:
                w[t] ^= w[c]
                h.append((c, t))
        try:
            lay = layered(p + r + anc, h)
            trace(p, r, anc, lay)
        except AssertionError:
            continue                             # the insertion destroyed a requirement
        loose += 1
        m = audit_budget(p, r, anc, lay)
        nonempty += m > 0
    print(f"K_(p,r), fixed p: three schedules for 2<=p<=7; {tested} random circuits at the minimum count, {short} with overlapping "
          f"edges, {doubles} double layers, {both} circuits with early and late ones; {loose} circuits above it, {nonempty} with good leaves; "
          f"circuits with an extra label on a leaf wire: {on_leaf_wire[0]}")


def two_hubs_one_ancilla(r):
    """K_(2,r), 3r+4 gates, one clean ancilla (wire r+2), depth r+4."""
    z, layers = r + 2, [[] for _ in range(r + 4)]
    def put(i, c, t):
        layers[i - 1].append((c, t))
    put(1, 0, z), put(2, 1, z)
    for i in range(1, r + 1):
        for j, c in enumerate((0, z, 1)):
            put(i + 1 + j, c, i + 1)
    put(r + 3, 0, z), put(r + 4, 1, z)
    return layers


def check_two_hubs_one_ancilla():
    for r in range(2, 301):
        layers = two_hubs_one_ancilla(r)
        assert len(layers) == r + 4 and sum(map(len, layers)) == 3 * r + 4
        trace(2, r, 1, layers)
    print("K_(2,r), one ancilla: 3r+4 gates and depth r+4 for 2<=r<=300")


def direct(p, r):
    """Compute and uncompute every requirement: 2pr gates, depth 2r."""
    out = []
    for k in range(r):
        out += [[(i, p + (i + k) % r) for i in range(p)]] * 2
    return out


def check_damage(trials):
    """Negative controls: a schedule with one gate removed, reversed or doubled must be rejected."""
    cases = [(3, 9, 0, min_stream(3, 9)), (4, 12, 1, one_ancilla(4, 12)), (4, 13, 0, no_ancilla(4, 13)),
             (2, 11, 0, streamed(11)), (2, 9, 1, two_hubs_one_ancilla(9))]
    caught = total = 0
    for p, r, anc, layers in cases:
        trace(p, r, anc, [x for x in layers if x])
        flat = [(i, j) for i, x in enumerate(layers) for j in range(len(x))]
        for _ in range(trials):
            i, j = rnd.choice(flat)
            bad = [list(x) for x in layers]
            c, t = bad[i][j]
            kind = rnd.randrange(3)
            if kind == 0:
                del bad[i][j]
            elif kind == 1:
                bad[i][j] = (t, c)
            else:
                bad[i].append((c, t))
            total += 1
            try:
                trace(p, r, anc, [x for x in bad if x])
            except AssertionError:
                caught += 1
    assert caught == total
    print(f"negative controls: {caught} of {total} damaged schedules rejected")


def examples(path):
    """The numbers in the table of examples: count and ASAP depth of the circuits in the paper."""
    asap = lambda n, x: len(layered(n, [g for lay in x for g in lay]))
    rows = ["p,r,C_min,depth_min_lower,depth_min_circuit,depth_plus2_no_ancilla,depth_plus2_one_ancilla,direct_count,direct_depth"]
    for p, r in ((2, 64), (2, 256), (3, 120), (3, 256), (4, 256), (8, 256), (8, 1024)):
        n, base = p + r, p * r + r + 2 * p - 2
        a = streamed(r) if p == 2 else min_stream(p, r)
        b = two_hubs_one_ancilla(r) if p == 2 else one_ancilla(p, r)
        c = no_ancilla(p, r) if p > 2 else None
        d = direct(p, r)
        for anc, x, count in ((0, a, base), (1, b, base + 2), (0, c, base + 2), (0, d, 2 * p * r)):
            if x:
                trace(p, r, anc, [y for y in x if y])
                assert sum(map(len, x)) == count
        low = ceil_div(3 * r, 2) + 3 if p == 2 else ceil_div(3 * (r - 2 * p + 2), 2)
        rows.append(",".join(map(str, (p, r, base, low, asap(n, a), asap(n, c) if c else "", asap(n + 1, b), 2 * p * r, asap(n, d)))))
    print("\n".join(rows))
    if path:
        with open(path, "w") as f:
            f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    out = sys.argv[sys.argv.index("--csv") + 1] if "--csv" in sys.argv else None
    check_kqr(20000)
    check_k2r(16000)
    check_fixed_p(4000)
    check_two_hubs_one_ancilla()
    check_damage(200)
    examples(out)
    print("ALL CHECKS PASSED")
