"""A unit collision measures the unit fraction without changing the table."""
from fractions import Fraction as F
from ring_positive import table
from ring_quadratic_view import mixtures
from ring_named_probe import bit_error
from ring_independent_clock import errors


if __name__=="__main__":
    e = F(1,10**8)
    assert bit_error()<e
    a,b = mixtures()
    assert a[0]==0 and b[0]==F(1,42)
    # On zero failures choose A with probability q.
    q = F(9901,10000)
    x,y = 1-q*(1-e)**384,q*(F(83,84)+e)**384
    assert max(x,y)<F(1,100)
    assert F(99,100)*F(83,84)**383>F(1,100)
    print("384 trials, upper errors",float(x),float(y))
    T = table(3,F(1,24),0)
    u,v = T[1][1][0]/2,T[1][2][0]/2
    l,h = errors(u+e,v-e,20000,197)
    assert max(l,h)<F(1,100)
    print("20000 two-stage trials, upper errors",float(l),float(h))
