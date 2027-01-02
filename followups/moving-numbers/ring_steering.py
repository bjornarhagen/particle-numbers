"""Do we need an absolute direction or a relative steering rule?"""
from fractions import Fraction as F
from functools import lru_cache
from ring_trigger import bounds
from ring_six_copies import masked


@lru_cache(None)
def endpoints():
    return bounds()[-2:]


def limits(k,p):
    x,y=endpoints()
    return (1-p/2)**k/2,masked(k,x,p*y)


if __name__=="__main__":
    for p in (F(1),F(49,50),F(19,20),F(9,10),F(1,2),F(1,4)):
        need=next(k for k in range(1,80) if limits(k,p)[0]<=F(1,100))
        works=next(k for k in range(1,80) if limits(k,p)[1]<=F(1,100))
        assert need<=works
        print("steering, necessary, sufficient, risk upper",p,need,works,float(limits(works,p)[1]))
