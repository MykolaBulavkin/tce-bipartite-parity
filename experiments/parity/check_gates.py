"""Independent check of gate lists made by overlap.cpp: exact labels and ASAP depth, stdlib only."""
import sys
for fn in sys.argv[1:]:
    rows=[tuple(map(int,x.split())) for x in open(fn)]; (m,l),g=rows[0],rows[1:]
    lab=[1<<i for i in range(2*m)]; d=[0]*(2*m); seen=set(); A=(1<<m)-1
    for c,t in g:
        lab[t]^=lab[c]; d[c]=d[t]=max(d[c],d[t])+1; x=lab[t]
        if t>=m and x.bit_count()==2 and x&A and x>>m: seen.add(x)
    assert lab==[1<<i for i in range(2*m)] and len(seen)==m*m, fn
    print(f"m={m} l={l} depth={max(d)} cx={len(g)} VERIFIED")
