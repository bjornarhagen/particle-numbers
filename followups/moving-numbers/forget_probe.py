"""Forget the probe channel and recover the one-stop law exactly, including each branch."""
from fractions import Fraction as F
from fresh_splits import cases, add
from change_stock import mass
from one_view import weight
from probe_timing import both


if __name__=="__main__":
    packets={add(z,p) for w in (11,12) for pair in cases(w) for z in pair for p in (0,1)}
    for x in sorted(packets):
        z=both(x)
        assert sum(v for (i,j),v in z.items() if i<0)==F(1,2)
        final=[F(0)]*(1+weight(x))
        first=[F(0)]*(1+weight(x))
        for (i,j),v in z.items():
            final[j]+=v
            if i>=0:
                first[i]+=2*v
            else:
                assert 2*v==mass(x,4)[j]
        assert tuple(final)==mass(x,2) and tuple(first)==mass(x,4)
    print("marginal checks",len(packets))
