"""Reproduce the false marker, then test the revised window."""
from collections import Counter
from itertools import product


def events(p,q,d,da,db,old=False):
    l=d+2 if old else max(3,d+2)
    r=l+2*d+4
    x=[r]+[k for k in range(d,-1,-1) for _ in range(p[k])]
    y=[0]+[k+l for k in range(d+1) for _ in range(q[k])]+[l+r]
    z=Counter()
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            if (da-db)%2:
                if i==j:
                    continue
                offset=(da+db+(j>i)-(i>j))//2
            else:
                offset=(da+db)//2
            z[u+v+offset]+=1
    return r,z


def marker(r,z):
    return [k for k in range(r-1,r+2) for _ in range(z[k])]


for old in (True,False):
    r,z=events([3],[1],0,-1,0,old)
    print("old" if old else "corrected",r,"occupied around reference",marker(r,z))
    assert marker(r,z)==([7] if old else [])
count=0
for d in range(3):
    words=list(product(range(3),repeat=d+1))
    for a,b,s,t in product(words,words,(-1,0,1),(-1,0,1)):
        r,z=events(a,b,d,s,t)
        assert marker(r,z)==([] if (s-t)%2 else [r+(s+t)//2])
        count+=1
print("independent parity-window checks",count)
