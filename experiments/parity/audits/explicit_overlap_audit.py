"""Layer-level audit of the explicit overlapped construction (paper, Section 2).
Uses only the formulas of the proof, not timetable.py. Python standard library.
Its sufficient condition uses the additive constant 5; the paper proves 3.
"""
from itertools import chain
from math import isqrt


def lg(x):
    return (x-1).bit_length()


def prefix_layers(q):
    if len(q) <= 1:
        return []
    a = list(zip(q[::2], q[1::2]))
    b = list(zip(q[1::2], q[2::2]))
    return [x for x in [a, *prefix_layers(q[1::2]), b] if x]


def reduce_layers(q):
    q = list(q)
    layers = []
    while len(q) > 1:
        # Odd-position wires accumulate their left neighbors; carry an odd tail.
        layers.append(list(zip(q[::2], q[1::2])))
        q = q[1::2] + (q[-1:] if len(q) % 2 else [])
    return layers, q[0]


def parameters(m, k, a):
    s, r = divmod(m-1, k)
    steps = [s] * (k-r) + [s+1] * r   # short steps first, unlike timetable.py
    S = max(steps)
    lam = max(2, lg(max(1, S-1)))
    T = 2*a+2*lam+1
    if a < 2 or T > s or m-s-1 > a*(s-6):
        return None
    h = (m-1)//(a-1)
    return steps, lam, T, S+T, h


def audit(m, k, a, *, reversed_steps=False):
    steps, lam, T, l, h = parameters(m,k,a)
    if reversed_steps:
        steps = steps[::-1]
    S = max(steps)
    N = m-1+l+2*h
    layers = [[] for _ in range(N+1)]
    # Event roles: walk and read/unread require a correct difference on control.
    def add(t, c, d, role='other'):
        assert 1 <= t <= N, (m,k,a,t,N)
        layers[t].append((c,d,role))
    for j in range(m):
        H = h-j//(a-1)
        # Walk on the unrolled cyclic path rather than iterating physical wires.
        for x in range(j+1,j+m):
            t = x-j+H+(l+h if x>=m else 0)
            add(t,x%m,m+j,'walk')
    e = 0
    breaks = {0}
    for s in steps:
        f = e+s
        t0 = f+h+1
        G = list(range(e+1,f))
        classes = [[] for _ in range(a)]
        for x in range(m):
            if x > f:
                c = (x-f)%a  # same expression in both right-side cases
            elif x < e:
                i = e-x-(S-s)
                assert i >= 0
                c = ((T-1-i) if i < a else (h+m+T-i)) % a
            else:
                continue
            classes[c].append(x)
        assert max(map(len,classes)) <= s-1, (m,k,a,s,classes)
        for c, xs in enumerate(classes):
            unread = T-a+(c-(T-a))%a
            # Reverse accumulator order, to avoid copying assignments.
            for x,g in zip(xs, G[::-1]):
                add(t0+c,x,g,'read')
                add(t0+unread,x,g,'unread')
        folds, root = reduce_layers(G)
        b = t0+a
        for i,F in enumerate(folds, start=lam-len(folds)):
            for c,d in F:
                add(b+i,c,d)
                add(b+2*lam-i,c,d)
        add(b+lam-2,e,f)
        add(b+lam-1,f,e)
        add(b+lam,root,e)
        e = f
        breaks.add(f)
    assert e == m-1
    q = list(range(m))
    raw = [1<<i for i in range(2*m)]
    lab = raw.copy()
    D = [raw[i]^raw[(i-1)%m] for i in q]
    count = 0
    explicit_depth = 0
    clocks = [0]*(2*m)
    def apply(L):
        nonlocal count, explicit_depth
        wires = [i for c,d,*_ in L for i in (c,d)]
        assert len(wires) == len(set(wires)), (m,k,a,L)
        explicit_depth += bool(L)
        for c,d,*_ in L:
            lab[d] ^= lab[c]
            clocks[c] = clocks[d] = max(clocks[c],clocks[d])+1
            count += 1
    apply([(j,m+j) for j in q])
    for L in prefix_layers(q)[::-1]:
        apply(L)
    assert lab[:m] == [raw[0],*D[1:]]
    visits = [{j} for j in q]
    pos = q.copy()
    for t,L in enumerate(layers[1:],1):
        for c,d,role in L:
            if role in ('read','unread','walk'):
                assert lab[c] == D[c], (m,k,a,t,role,c,lab[c],D[c])
            if role == 'walk':
                j = d-m
                assert c == (pos[j]+1)%m and c not in visits[j]
                assert lab[d] == raw[d]^raw[pos[j]]
                visits[j].add(c)
                pos[j] = c
        apply(L)
        for c,d,role in L:
            if role == 'walk':
                assert lab[d] == raw[d]^raw[c]
    assert all(len(v)==m for v in visits)
    assert all(lab[i]==D[i] for i in range(m-1))
    fix = [i for i in range(1,m-1) if i not in breaks]
    folds, root = reduce_layers(fix)
    for L in folds:
        apply(L)
    apply([(root,m-1)])
    for L in folds[::-1]:
        apply(L)
    assert lab[m-1] == raw[m-1]
    for L in prefix_layers([m-1,*range(m-1)]):
        apply(L)
    apply([((j-1)%m,m+j) for j in q])
    assert lab == raw
    F=2*m-m.bit_count()-(m.bit_length()-1)-1
    exact=m*m+3*m+2*F+k*(2*m-5)-3
    assert count == exact, (m,k,a,count,exact)
    bound = m+l+2*h+6*lg(m)+2
    assert explicit_depth <= bound
    return max(clocks), count, bound


def main():
    n = mixed = 0
    for m in [*range(10,49), 63,64,65,79,95,96,111,127,128]:
        for k in range(1,(m-1)//9+1):
            for a in range(2,(m-1)//(2*k)+1):
                p=parameters(m,k,a)
                if p is None: continue
                audit(m,k,a)
                n+=1
                if (m-1)%k:
                    audit(m,k,a,reversed_steps=True)
                    mixed+=1
    print(f'INDEPENDENT_OK {n} parameter triples; {mixed} additional reversed mixed-step cases', flush=True)
    for m,k,a in [(64,3,5),(128,4,9)]:
        print(f'm={m}, K={k}, alpha={a}: ASAP/count/bound={audit(m,k,a,reversed_steps=True)}',flush=True)
    for m in [64,128,256,512,1024]:
        F=2*m-m.bit_count()-(m.bit_length()-1)-1
        print('formula',m,m*m+3*m+2*F+{64:3,128:4,256:8,512:10,1024:16}[m]*(2*m-5)-3)

if __name__=='__main__':
    main()
