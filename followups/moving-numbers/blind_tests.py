"""Held-out rational inputs and an indistinguishable nonlinear gate on the training set."""
from fractions import Fraction as Q
from random import Random
from blind_readers import dot, infer, experiment


if __name__=="__main__":
    rng=Random(270)
    B=((2,1,-2),(-1,1,1),(1,-1,1))
    count=0
    for f in (Q(1,16),Q(0),Q(-1,16),Q(49,121)):
        table,teacher=experiment(B,f)
        readers=infer(table)
        assert len(readers)==(3 if f>0 else 1)
        for j in range(50):
            a,b=[tuple(Q(rng.randint(-23,23),rng.randint(2,13)) for i in range(3)) for k in range(2)]
            p=teacher(a,b)
            for w in readers:
                assert dot(w,p)==dot(w,a)*dot(w,b)
                count+=1
    print("held-out reader products",count)
    table,teacher=experiment(B,Q(1,16))
    def altered(a,b):
        p=teacher(a,b)
        return p[0]+a[0]*a[1]*b[0]*b[1],p[1],p[2]
    e=[(1,0,0),(0,1,0),(0,0,1)]
    assert all(altered(x,y)==teacher(x,y) for x in e for y in e)
    a=(1,1,0)
    w=B[0]
    assert dot(w,altered(a,a))-dot(w,a)**2==2
    print("same nine training products, ordinary held-out error",2)
    try:
        infer(experiment(B,Q(2))[0])
        raise AssertionError("unreported irrational roots")
    except ValueError as err:
        assert str(err)=="unresolved polynomial"
        print("irrational positive control",err)
