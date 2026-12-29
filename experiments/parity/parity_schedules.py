"""Ancilla-free and one-ancilla CX schedules for K(m,m) parity coverage.

Wires: A_i -> i, B_j -> m+j, clean ancilla (cyclic only) -> 2m.
A circuit is a list of (control, target); phases sit on B_j when its label is a_i^b_j.
  direct(m)       compute/uncompute every pair, 0 ancillas
  cyclic(m)       Cyclic, 1 clean ancilla
  batching(m,w)   C. Xu's batching construction (private communication, described
                  with permission), our own implementation, 0 ancillas
  moving(m,l)     moving-break schedule (this work), 0 ancillas
"""
import math

def prefix(q):
    if len(q) < 2: return []
    return ([(q[i],q[i+1]) for i in range(0,len(q)-1,2)] + prefix(q[1::2])
            + [(q[i],q[i+1]) for i in range(1,len(q)-1,2)])

def direct(m):
    g=[]
    for t in range(m):
        for _ in range(2):
            g += [((j+t)%m, m+j) for j in range(m)]
    return g

def cyclic(m):
    z=2*m; P=prefix(list(range(m)))
    g=[(j,m+j) for j in range(m)]
    g+=[(0,z),(m-1,z)]+P[::-1]
    for t in range(1,m):
        for j in range(m):
            i=(j+t)%m; g.append((i if i else z, m+j))
    g+=P+[(m-1,z),(0,z)]+[((j-1)%m,m+j) for j in range(m)]
    return g

def tree(B):
    """CX tree mapping e_0 to all-ones; every reached wire hits one fresh wire per layer."""
    g=[]; r=1
    while r<len(B):
        k=min(r,len(B)-r); g+=[(B[i],B[r+i]) for i in range(k)]; r+=k
    return g

def batching(m,w=None):
    if w is None: w=math.isqrt(m-1)+1
    A=list(range(m)); B=list(range(m,2*m)); P=prefix(A); g=[]; skipped=set()
    for s in range(0,m,w):
        l=min(w,m-s); act=[]
        for j in range(m):
            r=(j+s)%m
            if r+l>m: skipped.update((r+u)%m for u in range(l))
            else: act.append((j,r))
        g+=[(r,m+j) for j,r in act]
        if l>1:
            g+=P[::-1]
            for u in range(1,l): g+=[(r+u,m+j) for j,r in act]
            g+=P
        g+=[(r+l-1,m+j) for j,r in act]
    T=tree(B)
    for i in sorted(skipped):
        F=T[::-1]+[(i,B[0])]+T
        g+=F+F
    return g

class Rec:
    def __init__(s,n): s.g=[]; s.d=[0]*n
    def cx(s,c,t):
        d=s.d; v=(d[c] if d[c]>d[t] else d[t])+1; d[c]=d[t]=v; s.g.append((c,t))

def relocate(R,m,e,f):
    """wire e: a_e -> d_e ; wire f: d_f -> a_f ; every other A wire keeps d_i."""
    def fold(ws):
        # balanced binary fan-in; undoing it restores every wire in the same depth
        ws=sorted(ws,key=lambda x:R.d[x]); log=[]
        while len(ws)>1:
            nxt=[]
            for i in range(0,len(ws)-1,2):
                R.cx(ws[i],ws[i+1]); log.append((ws[i],ws[i+1])); nxt.append(ws[i+1])
            if len(ws)%2: nxt.append(ws[-1])
            ws=nxt
        return (ws[0] if ws else None),log
    k=(f-e)%m
    r1,L1=fold([(e+i)%m for i in range(1,k)])
    r2,L2=fold([(f+i)%m for i in range(1,m-k)])
    R.cx(e,f)
    if r1 is not None: R.cx(r1,f)      # a_f
    R.cx(f,e)                          # a_e ^ a_f
    if r2 is not None: R.cx(r2,e)      # a_f ^ a_{e-1} ^ a_e ^ a_f = d_e
    for x,y in reversed(L1): R.cx(x,y)
    for x,y in reversed(L2): R.cx(x,y)

def timetable(m,l):
    """Explicit schedule for 1 <= l <= m/2 (m-1+l rounds, one break position per batch).

    Target j starts at a_j and crosses edges x=j+1..j+m-1 (mod m). It crosses x at round
    x-j while x<L_j, and at round x-j+l from x=L_j on; L_j = l if j<l, else m+l.
    Batch q covers rounds ql+1..(q+1)l up to round m-1 with edge (q+1)l mod m absent;
    the last batch covers rounds m..m+l-1 with edge l-1 absent.
    """
    T=m+l-1; R=[[] for _ in range(T+1)]
    for j in range(m):
        L=l if j<l else m+l
        for x in range(j+1,j+m): R[x-j+(l if x>=L else 0)].append((x%m,j))
    out=[]; t=1; q=0
    while t<=m-1:
        n=min(l,m-t); out.append(((q+1)*l%m,R[t:t+n])); t+=n; q+=1
    out.append((l-1,R[m:]))
    for e,rounds in out:                       # the two facts the proof needs
        for mv in rounds:
            xs=[x for x,_ in mv]; assert e not in xs and len(set(xs))==len(xs)
    return out

def moving(m,l):
    R=Rec(2*m); pl=timetable(m,l); rot=lambda e:prefix([(e+i)%m for i in range(m)])
    for j in range(m): R.cx(j,m+j)
    e=pl[0][0]
    for c,t in reversed(rot(e)): R.cx(c,t)
    for f,rounds in pl:
        if f!=e: relocate(R,m,e,f); e=f
        for mv in rounds:
            for x,j in mv: R.cx(x,m+j)
    for c,t in rot(e): R.cx(c,t)
    for j in range(m): R.cx((j-1)%m,m+j)
    return R.g

def batching_merged(m,w):
    """Same batches; consecutive fan-outs share their undo/redo (a small tightening)."""
    g=batching(m,w); L=[r for s in range(0,m,w) for r in [min(w,m-s)]]
    src=sorted({(r+u)%m for l in L for r in range(m-l+1,m) for u in range(l)})
    T=tree(list(range(m,2*m))); full=len(src)*2*(2*len(T)+1)
    g=g[:len(g)-full] if full else g
    if src:
        g+=T[::-1]
        for k,i in enumerate(src):
            if k: g+=T[::-1]+[(src[k-1],m)]
            g+=[(i,m)]+T
        g+=T[::-1]+[(src[-1],m)]+T
    return g

def depth(g,n):
    d=[0]*n
    for c,t in g:
        v=(d[c] if d[c]>d[t] else d[t])+1; d[c]=d[t]=v
    return max(d)

def verify(g,m,n):
    """Exact GF(2) label check: all m^2 pairs appear, every wire is restored."""
    L=[1<<i for i in range(2*m)]+[0]*(n-2*m); L0=L[:]; seen=set()
    maskA=(1<<m)-1
    for c,t in g:
        assert c!=t
        x=L[t]=L[t]^L[c]
        if x.bit_count()==2 and x&maskA and x>>m: seen.add(x)
    return len(seen)==m*m, L==L0

BATCH = {4:2, 8:4, 16:8, 32:16, 64:32, 128:43, 256:65, 512:105, 1024:129}

def main(limit):
    """Check every m = 2..32 with every l, then rebuild the depth table up to m = limit."""
    F=lambda m: len(prefix(list(range(m))))
    cases=0
    for m in range(2,33):
        L=math.ceil(math.log2(m))
        for l in range(1,m//2+1):
            g=moving(m,l); K=math.ceil((m-1)/l)
            if verify(g,m,2*m)!=(True,True): raise SystemExit(f"FAILED m={m} l={l}")
            if depth(g,2*m)>m+l+1+4*L+K*(2*L+4) or len(g)>m*(m+1)+2*F(m)+2*m*K:
                raise SystemExit(f"BOUND VIOLATED m={m} l={l}")
            cases+=1
    print(f"moving break: {cases} circuits, m = 2..32, all l <= m/2: "
          "all pairs present, registers restored, bounds hold")
    print("CX depth / CX count (each circuit verified)")
    print(f"{'m':>5} {'direct':>16} {'batching':>16} {'moving break':>16} {'cyclic, 1 anc':>16}")
    for m,l in BATCH.items():
        if m>limit: break
        row=[]
        for g,n in ((direct(m),2*m),(batching(m),2*m),(moving(m,l),2*m),(cyclic(m),2*m+1)):
            if verify(g,m,n)!=(True,True): raise SystemExit(f"FAILED at m={m}")
            row.append(f"{depth(g,n)}/{len(g)}")
        print(f"{m:>5} "+" ".join(f"{x:>16}" for x in row), flush=True)

if __name__=="__main__":
    import sys
    # usage: python3 parity_schedules.py [largest m, default 256, up to 1024]
    main(int(sys.argv[1]) if len(sys.argv)>1 else 256)
