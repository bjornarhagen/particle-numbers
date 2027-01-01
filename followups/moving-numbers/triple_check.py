"""Independent low-order check using moments of the actual launch polynomials."""
from fractions import Fraction as Q
from itertools import product
from triples import launch, reader, target
from moments import area, mul


for n in range(1,5):
    m = Q(2,15*n)
    count = 0
    for word in product(range(-n,n+1),repeat=3):
        a,b,c = word
        for sign in (-1,1):
            p = launch(word,n,sign)
            u = [-Q(sign,2),sign]
            assert area(p) == m*a
            assert area(p,u) == m*b/14
            assert area(p,u,u)/2 == m*(Q(a,56)+Q(c,196))
            count += 1
    print("capacity and exact launch checks",n,count)

# An independent three-point convolution with the higher terms discarded.
for x,y in product(product((-1,0,1),repeat=3),repeat=2):
    t = [0]*5
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            t[i+j] += a*b
    assert target(x,y) == tuple(t[:3])
print("ordinary convolution baselines",27**2)
