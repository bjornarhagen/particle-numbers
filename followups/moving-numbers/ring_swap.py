"""A randomized swap of the two starting positions, with a recorded coin."""
from fractions import Fraction as F
from ring_cubic import responses,interval,column,subtract
from ring_scores import cost
from ring_stop import law


def swap_test(q,cap=F(1,2)):
    rows=[(responses(a,q,1,2),responses(a,q,2,1)) for a in (0,1)]
    assert rows[0][0]==rows[0][1]
    near,far=rows[1]
    delta=interval(subtract(column(far,2),column(near,2)),0,cap)
    t=min(delta)/4
    # Mean of sign times the two-loss indicator is zero or at least 2t.
    # On either label the second moment about t is at most E[T]+t^2.
    v=max(max(interval(column(r,2),0,cap)) for pair in rows for r in pair)+t*t
    # Divide by 1+t to keep absolute scores bounded by one.
    return t,cost(t/(1+t),v/(1+t)**2)


if __name__=="__main__":
    for q in (F(1,5),F(1,2),F(1)):
        t,n=swap_test(q)
        print("rate, threshold, sufficient",q,float(t),n)
