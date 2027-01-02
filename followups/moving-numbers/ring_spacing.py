"""Check the coefficient bounds and the exact response gaps."""
from fractions import Fraction as F
from ring_thin import feature

for w in range(5,151):
    p=F(1,w)
    for h in range(2,(w-1)//2+1):
        l=w-2*h
        n=l+h
        assert (1-p)**n>=F(1,4)
        if l>=2:
            assert h*(l-1)>=n-2 and n-2>=F(w,4)
for x,y,j in (("BB","BC",0),("IIB","IAB",1)):
    print(x,y,"response coefficient",abs(feature(x)[j]-feature(y)[j]))
print("coefficient bounds through weight 150")
