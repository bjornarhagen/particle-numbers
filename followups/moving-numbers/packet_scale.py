"""Independently check exact input perturbations and transient cancellation."""
from fractions import Fraction as Q


if __name__=="__main__":
    for k in (1,2,4,8,12):
        power=2**k
        coarse=(1+Q(1,2*power))**power
        fine=(1+Q(1,4*power))**power
        assert coarse>=Q(3,2) and fine<Q(4,3)
        print(k,"stages, sensitivity",power,"errors %.6g %.6g"%(float(coarse-1),float(fine-1)))
    for k in (1,10,1000):
        # Unit driver, two equal weights and centers at +2k and -2k.
        v=0
        partial=[]
        for y in (2*k,-2*k):
            v+=Q(y,2)
            partial.append(v)
        assert max(partial)==k and v==0
    print("last temporary and final vertical shifts",partial)
