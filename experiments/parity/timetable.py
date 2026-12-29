"""Explicit timetable for the overlapped moving break: ancilla-free K(m,m), depth m + O(sqrt m).
Run: python3 timetable.py [m ...]. Every round is checked for disjoint wires, all labels are exact."""
import sys
from math import ceil
lg = lambda n: max(0, (n - 1).bit_length())

def prefix(q):
    if len(q) < 2: return []
    p = list(zip(q[::2], q[1::2]))
    return [p] + prefix(q[1::2]) + ([list(zip(q[1::2], q[2::2]))] if len(q) > 2 else [])

def fold(w):                                   # layers summing w into w[0]
    out = []
    while len(w) > 1: out.append([(w[i+1], w[i]) for i in range(0, len(w)-1, 2)]); w = w[::2]
    return out

def params(m, K, alpha):
    """Steps, l, h, T for K relocations and read-phase length alpha, or None if inadmissible."""
    a, r = divmod(m - 1, K); smax = a + (r > 0)
    lam = max(2, lg(smax - 1)); T = 2*alpha + 2*lam + 1
    if a < 2 or alpha < 2 or T > a: return None
    return [a + (i < r) for i in range(K)], smax + T, (m - 1)//(alpha - 1), T, lam, smax

def bound(m, K, alpha):
    p = params(m, K, alpha); return p and m + p[1] + 2*p[2] + 6*lg(m) + 2

def build(m, K, alpha):
    """List of layers (each a list of CX pairs), or None if some class exceeds the accumulators."""
    p = params(m, K, alpha)
    if not p: return None
    steps, l, h, T, lam, smax = p; N = m - 1 + l + 2*h; phi = 2*lam + 1
    R = [[] for _ in range(N + 1)]; H = lambda j: h - j//(alpha - 1)
    for j in range(m):                         # traversal: token j crosses w at a fixed round
        for w in range(m):
            if w != j: R[w - j + H(j) + (0 if w > j else m + l + h)].append((w, m + j))
    e = 0; breaks = [0]
    for s in steps:
        f = e + s; t0 = f + h + 1; G = list(range(e + 1, f)); cls = [[] for _ in range(alpha)]
        for x in range(m):                     # residue class of the read of d_x
            if x > f:
                i = x - f; c = i if i < alpha else next(t for t in range(alpha) if (i - 1 - t) % alpha == alpha - 1)
            elif x < e:
                i = e - x - (smax - s)
                if i < alpha: c = T - 1 - max(i, 0)
                else:                          # hole seen in the unread phase, second turn
                    c = next(t for t in range(T - alpha, T) if (h + m + l + h - (h + 1 + s + e - x + t)) % alpha == alpha - 1)
            else: continue
            cls[c % alpha].append(x)
        if max(map(len, cls)) > len(G): return None
        for c, xs in enumerate(cls):
            u = next(t for t in range(T - alpha, T) if t % alpha == c)
            for x, g in zip(xs, G): R[t0 + c].append((x, g)); R[t0 + u].append((x, g))
        F = fold(G); F = [[]]*(lam - len(F)) + F; b = t0 + alpha
        for k, L in enumerate(F): R[b + k] += L; R[b + 2*lam - k] += L
        R[b + lam - 2].append((e, f)); R[b + lam - 1].append((f, e)); R[b + lam].append((G[0], e))
        e = f; breaks.append(f)
    enc = prefix(list(range(m)))
    fix = [x for x in range(1, m - 1) if x not in set(breaks)]; Fo = fold(fix)
    dec = prefix([m - 1] + list(range(m - 1)))
    return ([[(j, m + j) for j in range(m)]] + enc[::-1] + R[1:] + Fo + [[(fix[0], m - 1)]] + Fo[::-1]
            + dec + [[((j - 1) % m, m + j) for j in range(m)]])

def check(m, layers):
    lab = [1 << i for i in range(2*m)]; seen = set(); A = (1 << m) - 1; d = [0]*(2*m); n = 0
    for L in layers:
        w = [x for g in L for x in g]; assert len(w) == len(set(w)), "wire used twice in a round"
        for c, t in L:
            lab[t] ^= lab[c]; d[c] = d[t] = max(d[c], d[t]) + 1; n += 1; x = lab[t]
            if t >= m and x.bit_count() == 2 and x & A and x >> m: seen.add(x)
    assert lab == [1 << i for i in range(2*m)], "registers not restored"
    assert len(seen) == m*m, "pairs missing"
    return max(d), n

def search(m, tries=40):
    c = sorted((b, K, a) for K in range(1, m//6 + 1) for a in range(2, m//(2*K) + 1) if (b := bound(m, K, a)))
    for b, K, a in c:
        g = build(m, K, a) if quick(m, K, a) else None
        if g: return b, K, a, g

def quick(m, K, alpha):                        # necessary count: reads fit into the accumulators' slots
    a = (m - 1)//K; return m - 1 - a <= alpha*(a)

if __name__ == "__main__":
    for m in map(int, sys.argv[1:] or [64, 128, 256, 512, 1024]):
        r = search(m)
        if not r: print(m, "no admissible parameters"); continue
        b, K, a, g = r; p = params(m, K, a); d, n = check(m, g); assert len(g) <= b
        print(f"m={m} K={K} alpha={a} l={p[1]} h={p[2]} bound={b} rounds={len(g)} depth={d} cx={n} VERIFIED", flush=True)
