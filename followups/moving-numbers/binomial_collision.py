"""Weighted collisions and a sign polynomial at every binomial dimension."""
from math import comb,prod,pi,sin
from collections import Counter


if __name__=="__main__":
    for n in range(1,16):
        a,b=Counter(),Counter()
        for i in range(n+1):
            for j in range(n+1):
                x,y=2*i-n,2*j-n
                m=comb(n,i)*comb(n,j)
                a[x+y,y]+=m
                b[x+y,-y+(x+y)]+=m
        assert a==b
        for j in range(n):
            t=j+.31
            assert (-1)**(n-1)*sin(pi*t)*prod(t-i for i in range(1,n))>0
    print("identical complete outputs and sampled interval signs",15)
