"""Check marker spacing and possible aliasing without the path simulation."""
from itertools import product


def bands(d,m):
    return [set(range(start,start+width+1)) for start,width in
            [(0,3*d),(m,2*d),(2*m,2*d),(3*m,d),(4*m,0)]]


def disjoint(d,m):
    seen=set()
    for band in bands(d,m):
        if band & seen:
            return False
        seen |= band
    return True


for d in range(48):
    assert next(m for m in range(1,3*d+2) if disjoint(d,m))==3*d+1
print("first uniform disjoint spacing d=0..47", "3d+1")


def at(w,z):
    return sum(v*z**i for i,v in enumerate(w))


cases=0
for a,b,c in product(product(range(3),repeat=2),repeat=3):
    raw=[0]*17
    left=list(a)+[0,0,1]
    middle=list(b)+[0,0,1]
    right=list(c)+[0]*6+[1]
    for i,u in enumerate(left):
        for j,v in enumerate(middle):
            for k,w in enumerate(right):
                raw[i+j+k]+=u*v*w
    for z in (-2,1):
        A,B,C=[at(row,z) for row in (a,b,c)]
        got=[at(raw[i:i+4],z) for i in range(0,17,4)]
        assert got==[A*B*C,(A+B)*C,A*B+C,A+B,1]
    cases+=1
print("independent symbolic payload triples",cases)
