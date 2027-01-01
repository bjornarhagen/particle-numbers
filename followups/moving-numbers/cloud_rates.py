"""Exact coefficient inversion for the repeated-stock witness."""
from fractions import Fraction as Q
from math import comb


def inverse(n,k):
    a=[[Q(comb(n,i+j+1)) for j in range(k)]+[Q(i==j) for j in range(k)] for i in range(k)]
    for j in range(k):
        p=next(i for i in range(j,k) if a[i][j])
        a[j],a[p]=a[p],a[j]
        d=a[j][j]
        a[j]=[z/d for z in a[j]]
        for i in range(k):
            if i!=j:
                a[i]=[x-a[i][j]*y for x,y in zip(a[i],a[j])]
    return [row[k:] for row in a]


if __name__=="__main__":
    count=0
    for n in range(1,13):
        for k in range(1,n+1):
            b=inverse(n,k)
            for i in range(k):
                for j in range(k):
                    assert sum(b[i][r]*comb(n,r+j+1) for r in range(k))==(i==j)
            count+=1
            if n in (3,6,12) and k==n:
                print("n, exponent, inverse norm",n,2*k-1,max(sum(map(abs,row)) for row in b))
    print("exact inverse tests",count)
