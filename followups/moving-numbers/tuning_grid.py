"""Independent mesh maximum, deliberate mistuning and indistinguishable launches."""
from math import sin, cos, sqrt, pi, exp
from front_tuning import optimum, log_gain
from edge_minimum import jumps


if __name__=="__main__":
    for length in (2,8,32,128,512):
        d=optimum(length)
        # Maximize the reciprocal sensitivity directly over a dense regular grid.
        grid=[j*pi/40000 for j in range(1,20000)]
        score=lambda x:x*cos(x)*sin(x)**(length-1)
        trial=max(grid,key=score)
        assert abs(trial-d)<pi/40000 and score(trial)<=score(d)+1e-14
        # Two known offsets, both inside the invertible range.
        ratios=[exp(log_gain(length,d+q/sqrt(length))-log_gain(length,d)) for q in (-.25,.25)]
        # Unknown gain differs by exactly one part in a thousand.
        t=.001
        low=d/(1+t)
        a=jumps([1.]*length,low)
        b=jumps([low/d]*length,d)
        assert max(abs(x-y) for x,y in zip(a,b))<1e-12
        print(length,"known ratios %.6g %.6g, unknown ambiguity %.6g"%(*ratios,1-(low/d)**length))
