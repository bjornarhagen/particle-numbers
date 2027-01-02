"""Compare the reduced recursion with absolute labelled trajectories on six sites."""
from fractions import Fraction as F
from ring_finite_rules import finite
from ring_rule_price import mixed


if __name__ == "__main__":
    b,r,s,v = [finite(k) for k in (None,(0,1),(1,0),(0,2))]
    for f in range(2):
        for q in range(3):
            x,y = mixed(6,1,2,f,q)
            # B + (2-q)r + qs + (1-f)v in terms of absolute forced laws.
            a,h = [((2-q)*r[i]+q*s[i]+(1-f)*v[i]-(2-f)*b[1-i]) for i in range(2)]
            assert x<=h and y>=a and max(y,h)-min(x,a)<F(1,10**9)
    print("all six mixed laws agree with the absolute-coordinate kernel")
