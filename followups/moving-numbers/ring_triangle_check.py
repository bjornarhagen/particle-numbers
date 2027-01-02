"""Integer-scale family approaching separated times. All estimates are upper bounds."""
from fractions import Fraction as F
from ring_merge import unmerged


def bounds_family(k):
    # k even. A lifted relative walk has variance 2t.
    n,d,h,t = k**8,k**6,k**10,k**14
    assert k%2==0 and 2*h < t and d < n//2
    early = F(2*h,d*d)
    late = unmerged(F(t,2),d)
    far = 2*F(2*t,(n//2-d)**2)
    # exp(-h/4) <= 4/h. A shortened opposite pair window only needs h.
    fast = F(4,h)+F(2,3)**(h//n)
    return early,late,far,fast


if __name__ == "__main__":
    prev = (1,)*4
    for k in (8,16,32,64,128):
        v = bounds_family(k)
        assert all(0<a<b for a,b in zip(v,prev))
        prev = v
        print("scale, majority early, near late, far, opposite",k,*map(float,v))
