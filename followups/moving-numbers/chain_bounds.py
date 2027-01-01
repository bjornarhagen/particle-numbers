"""Independent integer bookkeeping for the path of a monomial and the depth bound."""
from fractions import Fraction as Q


if __name__=="__main__":
    m=12
    t=Q(1,4)
    eps=sum((m-j-1)*t**(m+j) for j in range(m-1))
    assert eps<Q(1,10**6)
    for goal in (t,Q(1)):
        h=0
        error=0
        while error<goal:
            error=2*error+eps
            h+=1
        print("target, minimum depth by error budget",goal,h)
    weight=t**(m-1)
    for _ in range(2*m-2):
        weight+=weight
        assert weight<=1
    assert weight==1
    print("unshared multiplication leaves",m*2**(2*m-2))
