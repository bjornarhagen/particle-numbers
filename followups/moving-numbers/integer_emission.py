"""Directly expand short words with the integer-output rule, then count value fibers."""
from itertools import product


def collide(w):
    result=w[0]
    for y in w[1:]:
        result="".join({"I":y,"A":"IIB","B":"IIA"}[x] for x in result)
    return tuple(result.count(s) for s in "IAB")


if __name__=="__main__":
    p,t=0,1
    for n in range(1,11):
        got={collide(w) for w in product("AB",repeat=n)}
        assert len(got)==t+1 and {i+2*(a+b) for i,a,b in got}=={2**n}
        assert {i for i,a,b in got}=={p}
        p,t=2*t,p+t
    for v in range(35):
        packets=[x for x in product(range(v+1),repeat=3) if x[0]+2*(x[1]+x[2])==v]
        assert len(packets)==(v//2+1)*(v//2+2)//2
    print("expanded words",2**11-2,"full packet count at 4096",2049*2050//2)
