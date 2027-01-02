"""Usage: count_search.py q r ancillas C.  Exact feasibility: does a restored CX network on K(q,r) (+a clean ancillas) with exactly C CX exist
that makes every cross pair appear as some wire label? Meet in the middle on the label tuple.
A gate sequence g1..gC; labels after k gates. Forward half: apply k1 gates from identity, record union of
pairs seen at outputs. Backward half: from identity apply k2 gates (CX is self-inverse, so the backward
sequence reversed is the second half); outputs seen along it are the labels reached in the second half.
Gates whose control has label 0 change nothing and are skipped, so C counts the other gates.  Use: the paper needs
only ancillas = 0 and C at or one below the minimum count.  Time and memory grow exponentially with C."""
import sys,itertools
q,r,a,C=map(int,sys.argv[1:5]); n=q+r; N=n+a
init=tuple([1<<i for i in range(n)]+[0]*a)
P={}
for i in range(q):
    for j in range(q,n): P[(1<<i)|(1<<j)]=len(P)
FULL=(1<<len(P))-1
moves=[(c,t) for c in range(N) for t in range(N) if c!=t]
def expand(k):
    # map labels-> set of masks (keep only maximal masks)
    cur={init:{0}}
    for _ in range(k):
        nxt={}
        for lab,masks in cur.items():
            for c,t in moves:
                if lab[c]==0: continue
                L=list(lab);L[t]^=lab[c];L=tuple(L);bit=P.get(L[t]);
                s=nxt.setdefault(L,set())
                for m in masks: s.add(m|(1<<bit) if bit is not None else m)
        for L,s in nxt.items():
            if len(s)>1:
                s2=sorted(s,key=lambda m:-bin(m).count('1'));keep=[]
                for m in s2:
                    if not any(m|k==k for k in keep): keep.append(m)
                nxt[L]=set(keep)
        cur=nxt
    return cur
k1=(C+1)//2;k2=C-k1
F=expand(k1);Bk=expand(k2)
# in the backward half, labels seen are the intermediate states; the meeting state's own labels were counted in F.
ok=False
for L,ms in F.items():
    if L in Bk:
        for m1 in ms:
            for m2 in Bk[L]:
                if m1|m2==FULL: ok=True;break
            if ok:break
    if ok:break
print(f'K({q},{r}) ancillas={a} C={C}: feasible={ok}  (forward states {len(F)}, backward {len(Bk)})')
