"""Exact cancellation and normalization by rational interpolation."""
from fractions import Fraction as Q
from math import prod, factorial as fact


def terms(n,k):
    D=n+k-1
    nodes=list(range(k))+list(range(n,D+1))
    w={j:Q(1,prod(j-h for h in nodes if h!=j)) for j in nodes}
    c=sum(w[j] for j in nodes if j>=n)
    return w,c


if __name__=="__main__":
    cases=0
    for n in range(1,13):
        for k in range(1,n+1):
            w,c=terms(n,k)
            D=n+k-1
            assert all(w[D-j]==-v for j,v in w.items())
            assert c==Q((-1)**(k-1)*fact(n-k)*fact(2*k-2),fact(k-1)**2*fact(D))
            for degree in range(2*k):
                assert sum(v*j**degree for j,v in w.items())==int(degree==2*k-1)
            cases+=1
            if k==n and n<=5:
                print("n, normalized coefficients",n,*[w[j]/c for j in range(n,D+1)])
    print("rational identities",cases)
