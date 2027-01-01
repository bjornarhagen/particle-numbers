"""Cycle witness for all odd length pairs in a finite range."""
from math import gcd

for p in range(1,32,2):
    for q in range(1,32,2):
        g=gcd(p,q)
        n=1
        signs=[]
        seen=set()
        while n not in seen:
            seen.add(n)
            m=1+(n-1+p)%(p+q)
            signs.append(-p if m>n else q)
            n=m
        assert n==1 and max(seen)==p+q-g+1
        assert len(seen)==(p+q)//g
        assert sum(x*(-1)**i for i,x in enumerate(signs))!=0
        assert sum((1 if x<0 else -1)*(-1)**i for i,x in enumerate(signs))!=0
print("256 first-obstruction cycles checked for both operations")
