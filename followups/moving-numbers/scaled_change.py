"""A separate monomial expansion for fractional interventions."""
from fractions import Fraction as Q
from itertools import product


if __name__=="__main__":
    checked=0
    for m in range(2,7):
        for vals in product((-1,0,1),repeat=m-1):
            for r in (1,2,5,16):
                # Multiply each nonconstant term by the last power, then reduce.
                terms={(m-1)+j:c for j,c in enumerate(vals,1)}
                z=[0]*m
                for j,c in terms.items():
                    z[j-m+1]=Q(c,r)
                assert all(abs(k*x)<=1 for x in z for k in range(r+1))
                assert tuple(r*x for x in z)==(0,)+vals
                checked+=1
    print("bounded scaled additions",checked)
