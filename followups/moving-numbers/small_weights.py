"""Directly enumerate quotient products without solving the cubic-coefficient equations."""
from itertools import product
from weight_cost import SIX
from whole_word import packet


def direct(W):
    for p,q in product(range(1-W,W),repeat=2):
        if not p*q or abs(p)==abs(q):
            continue
        for n in range(abs(p)+abs(q),W):
            for r in range(1,W*(W-n)+1):
                for Z in range(1,W*(W-n)//r+1):
                    m=W*(W-n)-r*Z
                    raw=[t*t-n*t-m for t in (p,q)]
                    if any(s%r for s in raw):
                        continue
                    U,V=(s//r for s in raw)
                    for d in range(W+1):
                        for b in range(max(abs(U),abs(V)),Z+1):
                            a=W*Z-d*Z-b*W
                            if a>=0 and p*U==a+b*p+d*U and q*V==a+b*q+d*V:
                                yield p,q,n,r,Z,m,U,V,d,b,a


if __name__=="__main__":
    for W in range(1,7):
        cases=list(direct(W))
        assert bool(cases)==(W==6)
        print("W and feasible partial products",W,len(cases))
    E=SIX[0]
    for x,y,z in product(E,repeat=3):
        assert packet(SIX,packet(SIX,x,y),z)==packet(SIX,x,packet(SIX,y,z))
    print("64 associative triples checked")
