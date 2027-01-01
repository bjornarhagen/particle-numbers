"""Use one reader unchanged while changing only high-product feedback."""
from fractions import Fraction as Q
from random import Random
from near_readers import evaluate
from split_readers import retaining, basis


if __name__=="__main__":
    rng=Random(272)
    tested=0
    for m in (2,3,4,12,32):
        top=basis(m)[-1]
        for j in range(40):
            a=(0,)+tuple(Q(rng.randint(-8,8),8) for i in range(m-1))
            assert retaining(top,a,0)==(0,)*m
            assert retaining(top,a,1)==a
            tested+=1
        t=Q(1,4)
        e=basis(m)[1]
        gaps=[abs(evaluate(retaining(top,e,k),t)-evaluate(top,t)*t) for k in (0,1)]
        assert gaps==[t**m,t-t**m]
        print("order, error at zero and unit feedback",m,*['%.10g'%float(v) for v in gaps])
    print("all hidden vector checks",tested)
