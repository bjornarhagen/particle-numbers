"""Cross-check the finite decision procedure on delayed distinctions."""
from fractions import Fraction as F
from ring_late_moments import graded, gap
from ring_table_equivalence import compare
from ring_interval_words import predict
from ring_observable_ideal import span
from math import factorial


if __name__=="__main__":
    p = F(2,3)
    for r in range(2,6):
        t,u = [graded(r,s) for s in (0,1)]
        ok,reason = compare(t,u,p)
        assert not ok and reason[0]=="visible product"
        # Difference in normalized final readings divided by the directional count.
        for j in range(1,r):
            w,d = [(1,)]*j,2*j+1
            a,b = [predict(v,p,[2,2],w,d) for v in (t,u)]
            delta = (b-a)/2**(d-1)
            expected = gap(r,p)/(2**(j+1)*factorial(j)) if j==r-1 else 0
            assert delta==expected
        print("r, launch size, difference in right-heading mass",r,r+2,delta)
    t,u = [graded(3,s) for s in (0,1)]
    _,visible,_ = span(t,F(0))
    assert len(visible)==1
    print("retention removed, weight sees mass only")
