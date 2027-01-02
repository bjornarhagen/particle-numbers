"""Unknown survival and independent Poisson heading refreshes."""
from fractions import Fraction as F
from ring_probes import observe
from ring_headings import spatial
from ring_packet import diff,signals,baseline,counts
from ring_memory import formula


def signal(x,p):
    w,r,s,j=observe(x)
    return w,r,p*s,p*j


if __name__=="__main__":
    assert signal((1,0,0,0),1)==signal((0,1,0,0),F(1,3))
    for p in (0,F(1,3),F(2,3),1):
        read=spatial(3,p)
        for w in ("IAA","AAA","IAB","AAB","IBC","ABB","ABC","BCC"):
            z=signals(diff(read(w,5),read(baseline(w),5)))
            assert tuple(t*9 for t in z)==tuple(t*p for t in formula(*counts(w)))
        print("keep",p,"IBB minus IBC, S5",read("IBB",5)[0]-read("IBC",5)[0])
        read.clear()
