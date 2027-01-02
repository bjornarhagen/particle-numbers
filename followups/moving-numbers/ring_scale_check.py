"""Check one preparation against all cancellation conditions."""
from itertools import product
from ring_bias_scale import contrast

tests=0
for l,h in product(range(60),repeat=2):
    L,H=4*l+2,4*h+1
    assert H%4==1 and L%4==2
    for n in (5,8,17,61):
        assert contrast(L,H,n,1,1,1)!=0
        assert (L-6*n-19*(H-2))*H*(L-H)!=0
        tests+=1
print("calibration and both contrast coefficients",tests)
