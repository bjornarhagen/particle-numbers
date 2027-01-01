"""Build the polynomial by repeated multiplication, then recover its first coefficients."""
from fractions import Fraction as Q
from cloud_rates import inverse


if __name__=="__main__":
    count=0
    for n in range(1,9):
        for k in range(1,n+1):
            b=inverse(n,k)
            for d in (Q(1,10),Q(-1,100)):
                c=[Q((j+1)*(-1)**j,j+2) for j in range(k)]
                p=c[:]
                for step in range(n):
                    p=[z*d+w for z,w in zip(p+[0],[0]+p)]
                observed=[p[n-s]/d**s for s in range(1,k+1)]
                for j in range(k):
                    assert sum(x*y for x,y in zip(b[j],observed))==d**j*c[j]
                count+=1
    print("polynomial reconstructions",count)
    for k in range(1,5):
        print("k, factor in N to halve asymptotic power term",k,2**(2*(2*k-1)))
