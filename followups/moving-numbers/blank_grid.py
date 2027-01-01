"""Check uniform pair certificates on rational grids, using cubic and quartic drift."""
from fractions import Fraction as Q
from itertools import product
from math import pi, cos


def grid_error(n,g):
    grid=[Q(i,n) for i in range(1,n+1)]
    values=[abs((b*g(-a)+a*g(b))/(a+b)-1) for a,b in product(grid,repeat=2)]
    return max(values+[abs(g(0)-1)])


if __name__=="__main__":
    for n in (3,5,8,16):
        # |g''| <= .3+.12.
        def g(x):
            return 1+3*x+x**3/20-x**4/100
        coarse=grid_error(n,g)
        fine=grid_error(4*n,g)
        assert fine<=coarse+Q(42,800*n*n)
        # Every grid site sees one. A centered half-step pair is biased.
        def aliased(x):
            return 1+(1-cos(2*pi*n*float(x)))/(2*pi*n)**2
        diff=abs(aliased(Q(1,2*n))-1)
        assert grid_error(n,aliased)<2e-14
        assert .05/n**2<=diff<=1/(8*n*n)
        print("spacing 1/%d unseen bias %.7g certificate %.7g"%(n,diff,1/(8*n*n)))
