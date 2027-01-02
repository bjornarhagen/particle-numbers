"""Rigorous sufficient and necessary trial counts for simple hypotheses."""
from fractions import Fraction as F
from math import factorial, isqrt,ceil
from ring_place import placed
from ring_stop import law,required


def enough(x,y):
    scale=10**30
    top=sum(1+isqrt(int(a*b*scale**2)) for a,b in zip(x,y))
    assert top<scale
    # Upper bound on log(100), certified by positive Taylor terms.
    logbound=F(4606,1000)
    assert sum(logbound**k/factorial(k) for k in range(28))>100
    return ceil(logbound*scale/(scale-top))


def bounds(q,x,y,fair):
    p,r=[placed(x,y,a,q,fair) for a in (0,1)]
    return required(p,r),enough(p,r)


if __name__=="__main__":
    for q in (F(1,5),F(1,2),1):
        u=required(law(5,q,"IIB"),law(5,q,"IAB"))
        print("uniform necessary",q,u)
        for x,y,fair in ((1,2,True),(0,4,False),(0,1,True),(0,0,True)):
            lo,hi=bounds(q,x,y,fair)
            print(x,y,fair,lo,hi,"uniform lower / placement upper",round(u/hi,3))
            if (x,y)==(1,2):
                assert hi<u
