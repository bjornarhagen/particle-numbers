"""Literal uniform starts. Check singleton classifications and a joint comparison."""
from ring_headings import spatial
from ring_packet import signals,diff,baseline
from ring_triple_stock import candidates
from blind_comparison import ZERO


for n in (3,5,7):
    read=spatial(n)
    for i,v in enumerate("IABC"):
        w=v*3
        s,j=signals(diff(read(w,5),read(baseline(w),5)))
        obs=(3+3*(i>=2),-n*read(w,1)[0],s*n*n,j*n*n)
        choices=candidates(obs,3,ZERO)
        assert tuple(int(k==i) for k in range(4)) in choices
        assert len(choices)==1+(i>=2)
    assert (read("BBC",5)[0]-read("BBB",5)[0])*n*n==-1
    for k in range(1,7):
        assert read("II",k)==read("AA",k)
    print("literal singleton and comparison checks",n)
    read.clear()
