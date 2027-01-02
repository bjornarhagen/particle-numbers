"""Verify preservation by all branch operators on a shrinking moment filtration."""
from fractions import Fraction as F
from ring_late_moments import graded, weights
from ring_four_signatures import donor


def moment(u,v,j):
    return sum(q*x**j for q,x in zip(u[5:],v))


if __name__=="__main__":
    checks = 0
    for r in range(3,8):
        v,h,eps = weights(r)
        n = range(r+5)
        T = graded(r,1)
        for p in (F(1,4),F(1)):
            for k in range(r-2):
                u = [0]*5+[a*b**k for a,b in zip(h,v)]
                assert all(not moment(u,v,j) for j in range(r-1-k))
                for a in n:
                    left = [u[i]*donor(T,p,i,a) for i in n]
                    right = [int(z==a)*sum(u[i]*donor(T,p,a,i) for i in n) for z in n]
                    fresh = [sum(u[i]*T[i][a][z] for i in n)-left[z]-right[z] for z in n]
                    for w in (left,right,fresh):
                        assert not any(w[:5])
                        assert all(not moment(w,v,j) for j in range(r-2-k))
                        checks += 1
    print(checks,"branch moment restrictions checked")
