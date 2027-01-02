"""Stress the selected reflected design without reselecting its positions."""
from fractions import Fraction as F
from itertools import product
from ring_place import placed
from ring_gain import enough
from ring_stop import law,required


def jitter(a,q,e,common=False):
    p={-1:e/2,0:1-e,1:e/2}
    z=[0,0,0]
    for b,x,y in product(p,repeat=3):
        u=b if common else x
        v=b if common else y
        mass=p[b]*p[x]*p[y]
        for j,t in enumerate(placed((1+u-b)%5,(2+v-b)%5,a,q,True)):
            z[j]+=mass*t
    assert sum(z)==1
    return tuple(z)


if __name__=="__main__":
    for q in (F(1,2),F(1)):
        base=required(law(5,q,"IIB"),law(5,q,"IAB"))
        for e in map(F,("0","1/20","1/10","1/4","1/2")):
            p,r=[jitter(a,q,e) for a in (0,1)]
            for a in (0,1):
                assert jitter(a,q,e,True)==placed(1,2,a,q,True)
            cost=enough(p,r)
            print(q,e,base,required(p,r),cost,round(base/cost,4))
