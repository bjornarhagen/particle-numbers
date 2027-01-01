"""Two central position histories versus a third site. Infinite-window identities."""
from itertools import product

def x(i,t,a,b):
    if i>=1:return -x(1-i,t,b,a)
    return min(b,max(0,t+i-a))-min(a,max(0,t+1-i))

# For the two central positions, the sum of (2,0),(0,2) is the history of (1,1).
for t in range(-10,30):
    for i in (0,1):
        assert x(i,t,2,0)+x(i,t,0,2)==x(i,t,1,1)
assert (2+0)+(0+2)!=1+1 and 2*0+0*2!=1*1
print("central trace identity at capacity two")

for a,b in product(range(16),repeat=2):
    m,l,r=[sum(x(i,t,a,b) for t in range(-3,34)) for i in (-1,0,1)]
    assert l-m==a+b and r-2*l+m==2*a*b
print("three-site affine identities passed on 256 count pairs")
