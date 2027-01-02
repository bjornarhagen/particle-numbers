"""Exact shortest histories and an independent finite-moment check."""
from fractions import Fraction as F
from ring_four_signatures import shortest
from ring_late_moments import graded, gap


if __name__=="__main__":
    for r in range(2,6):
        p = F(2,3)
        t,u = [graded(r,s) for s in (0,1)]
        a,b = shortest(t,p),shortest(u,p)
        for j in range(1,r):
            middle = (1,)*j
            diff = 4*(b([2,2],middle,[0])-a([2,2],middle,[0]))
            assert diff==(gap(r,p) if j==r-1 else 0)
            diff2 = 4*sum((w-v)*a([i],middle,[0]) for i,(v,w)
                          in enumerate(zip(t[2][2],u[2][2])) if w!=v)
            assert diff==diff2
        print("direct source and pair histories checked through r =",r)
