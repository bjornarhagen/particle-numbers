"""Independent audit via sorted coordinates and integrated spring potentials."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter


def audit(y,a):
    n=len(y)
    b=n-a
    colors=[(z+(i>=a))%2 for i,z in enumerate(y)]
    H=[sum(p!=q for p,q in zip(colors[:i],colors[1:i+1])) for i in range(n)]
    u=[z+h for z,h in zip(y,H)]
    cross=Counter((q-p)//2 for p in u[:a] for q in u[a:])
    prev=None
    motion=crowded=0
    for t in range(-1,15):
        z=sorted(p+(t if j<a else -t) for j,p in enumerate(u))
        row=[p-h for p,h in zip(z,H)]
        if prev is not None:
            steps=[q-p for p,q in zip(prev,row)]
            edges=[max(p,q) for p,q in zip(prev,row) if p!=q]
            assert len(set(edges))==len(edges)
            assert max(map(abs,steps),default=0)<=1
            assert steps.count(0)==2*cross[t-1]
            motion+=n-len(edges)
        if t>=0:
            crowded+=n-len(set(row))
        prev=row
    held=sum(H[i+j+1]>H[i+j] for i in range(a) for j in range(b))
    assert motion==2*a*b and crowded==2*held


n=0
for size in range(10):
    for row in combinations(range(9),size):
        for split in range(size+1):
            audit(row,split)
            n+=1
print("independent nine-slot rank checks with all splits",n)
M=8080
f=lambda i:(i*(2304+i*i)+6912)//13824
assert f(480)==M
areas=[sum(F(f(i)+f(i+1),2) for i in range(480)),
       sum(F(2*f(i)+f(i+1),3) for i in range(480))]
for area in areas:
    c=(480*M-area)/M**2
    assert 0<c<1
    print("potential correction for one occupied gap",c)
assert areas[0]!=areas[1]
