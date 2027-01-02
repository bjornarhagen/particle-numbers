"""Use the unscaled tie equation directly and check two cheap failures."""
from itertools import product
from ring_memory import formula


for l,h in product(range(30),repeat=2):
    for a in range(l+1):
        for b in range(a):
            left=(2*a+2*b-1+2*h)*(2*l+2*h-1)
            right=10*h*(2*h-1)
            assert left%2==1 and right%2==0
print("no light tie through 29 lights and 29 heavies")
assert formula(2,0,0,0)==formula(0,2,0,0)
# One copy plus the same light I. Both prepared packets weigh two.
assert formula(2,0,0,0)==formula(1,1,0,0)
print("two failures at size two")
