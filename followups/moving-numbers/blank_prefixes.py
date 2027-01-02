"""Independent contact counts, weight-free stopping and a lost-source control."""
from itertools import product
from one_view import prepare
from sample_cost import cheaper
from blank_stock import counters, slot_total, recover


if __name__=="__main__":
    checked=0
    M=4
    for light in (False,True):
        scale=4 if light else 9
        for x in product(range(M+1),repeat=4):
            n=sum(x)
            if n>M:
                continue
            samples=cheaper(x) if light else prepare(x)
            totals=tuple(i-1+(0 if light and j<2 else b//2)
                         for j,(i,a,b,c) in enumerate(samples))
            assert totals==counters(x,light)
            for h in product(*(range(t+1) for t in totals),range(M-n+1)):
                ready=slot_total(h[:4],light)+scale*h[4]==scale*M
                assert ready==(h==totals+(M-n,))
                if ready:
                    assert recover(h[:4],light)==x
                checked+=1
        # Replacing one missing input by an extra empty slot can certify a false zero.
        wrong=counters((0,0,0,0),light)
        assert slot_total(wrong,light)+scale*(M-1)<scale*M
        assert slot_total(wrong,light)+scale*M==scale*M
        assert recover(wrong,light)!=(1,0,0,0)
    print("all reachable prefixes, two protocols",checked)
