"""Exact: min depth (disjoint-CX layers) of a restored network on K(q,r) with a clean ancillas with at most CAP CX
that produces every cross pair. Meet in the middle over layer sequences (each layer is an involution)."""
import sys,itertools
q,r,a,CAP,D=map(int,sys.argv[1:6]);n=q+r;N=n+a
init=tuple([1<<i for i in range(n)]+[0]*a)
P={};
for i in range(q):
    for j in range(q,n):P[(1<<i)|(1<<j)]=len(P)
FULL=(1<<len(P))-1
def matchings(ws):
    if not ws: yield [];return
    w,rest=ws[0],ws[1:]
    yield from matchings(rest)
    for i,v in enumerate(rest):
        for m in matchings(rest[:i]+rest[i+1:]):
            yield [(w,v)]+m; yield [(v,w)]+m
LAYERS=[m for m in matchings(list(range(N))) if m]
def pmask(L):
    m=0
    for x in L:
        b=P.get(x)
        if b is not None:m|=1<<b
    return m
def add(store,L,m,c):
    lst=store.setdefault(L,[])
    for (m2,c2) in lst:
        if m|m2==m2 and c2<=c:return
    lst[:]=[(m2,c2) for (m2,c2) in lst if not (m2|m==m and c<=c2)]+[(m,c)]
def expand(k):
    allst={};cur={init:[(0,0)]};add(allst,init,0,0)
    for _ in range(k):
        nxt={}
        for L,lst in cur.items():
            for lay in LAYERS:
                X=list(L)
                for c,t in lay:X[t]^=X[c]
                X=tuple(X);pm=pmask(X)
                for m,cnt in lst:
                    cc=cnt+len(lay)
                    if cc>CAP:continue
                    add(nxt,X,m|pm,cc)
        for L,lst in nxt.items():
            for m,c in lst:add(allst,L,m,c)
        cur=nxt
    return allst
k1=(D+1)//2;k2=D//2
F=expand(k1);B=F if k2==k1 else expand(k2)
ok=any(m1|m2==FULL and c1+c2<=CAP for L,l1 in F.items() if L in B for m1,c1 in l1 for m2,c2 in B[L])
print(f'K({q},{r}) a={a} C<={CAP} D<={D}: feasible={ok} states {len(F)}/{len(B)}')
