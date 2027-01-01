"""Exact conditional moments and certificates for multiplication by x."""
from fractions import Fraction as Q
from math import factorial


def moments(p,tanh_q,K,lam=Q(1,2),sign=1):
    # Formal log derivative C*t/p - sign*lambda*tanh(q+sign*lambda*t/p).
    C=1+lam*lam
    h=[tanh_q]
    ell=[]
    a=[Q(1)]
    for j in range(2*K+1):
        ell.append((C/p if j==1 else 0)-sign*lam*h[j])
        a.append(sum(ell[i]*a[j-i] for i in range(j+1))/(j+1))
        h.append(sign*lam*(int(j==0)-sum(h[i]*h[j-i] for i in range(j+1)))/(p*(j+1)))
    return [v*factorial(i) for i,v in enumerate(a)]


def positive(matrix):
    # Exact successive Schur complements.
    a=[row[:] for row in matrix]
    for i in range(len(a)):
        if a[i][i]<=0:
            return False
        for j in range(i+1,len(a)):
            factor=a[j][i]/a[i][i]
            for k in range(i+1,len(a)):
                a[j][k]-=factor*a[i][k]
    return True


if __name__=="__main__":
    count=0
    for K in (1,2,4,6,9):
        for p in (512,2048,8192):
            for x in (Q(0),Q(1,3),Q(-7,8),Q(99,100)):
                m=moments(p,x,K)
                for s in (0,-1,1):
                    assert positive([[m[i+j]+s*m[i+j+1] for i in range(K+1)] for j in range(K+1)])
                    count+=1
    print("strict moment and unit support tests",count)
    m=moments(1,Q(0),3)
    print("low concentration, unit support passes",
          all(positive([[m[i+j]+s*m[i+j+1] for i in range(4)] for j in range(4)]) for s in (-1,1)))
