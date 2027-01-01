"""Receiver windows by areas cut from input rectangles, without time stepping."""
from fractions import Fraction as F
from itertools import product


def cdf(z,f,g,a,b):
    return sum(u*v*(-1)**(i+j)*max(z-a*(p+i)/4-b*(q+j)/4,0)**2/(2*a*b)
               for p,u in enumerate(f) for q,v in enumerate(g)
               for i in range(2) for j in range(2))


for a in (F(1,2),F(1,5),F(4,5)):
    for f,g in product(product((-2,0,1,3),repeat=2),repeat=2):
        assert cdf(F(0),f,g,a,1-a)==0
        assert cdf(F(1,2),f,g,a,1-a)==F(sum(f)*sum(g),16)
print("independent receiver area totals",768)
for f in [(3,1),(1,3),(2,-2)]:
    g=(3,1)
    w=[cdf(F(i,8),f,g,F(1,2),F(1,2)) for i in range(5)]
    print("masses by eighth-cell",f,[str(y-x) for x,y in zip(w,w[1:])])
