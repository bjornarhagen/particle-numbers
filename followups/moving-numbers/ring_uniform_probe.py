"""Recover an unordered stochastic table from two motion settings."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family
from ring_replacement import replace
from ring_four_signatures import shortest,example


def reconstruct(n,delta,plain,changed):
    assert 0<delta<1
    r = range(n)
    def arrays(read):
        d = [[2*read((x,),(y,),(x,))-5 for y in r] for x in r]
        def m(x,y,z):
            return 4*read((x,y),(z,),(0,))-20-6*d[0][z]
        return d,m
    d,m = arrays(plain)
    e,q = arrays(changed)
    t = 1-delta
    p = 2*n*(e[0][0]-t*d[0][0])/delta
    assert 0<p<=1
    def entry(x,y,z):
        baseline = p/n*(1-F(1,2*n))
        b = (q(x,y,z)-t*t*m(x,y,z)-delta*delta*baseline)/(t*delta)
        b -= sum(d[u][z] for u in r)/n
        return 2*(1-b*n/p)
    return p,tuple(tuple(tuple(entry(x,y,z) for z in r) for y in r) for x in r)


if __name__ == "__main__":
    for t,p,delta in ((family(0),F(1),F(1,2)),(family(1),F(2,5),F(1,3)),
                      (example(),F(1,4),F(1,2))):
        result = reconstruct(len(t),delta,shortest(t,p),shortest(replace(t,delta),p))
        assert result==(p,t)
        print("labels, recovered retention, entries",len(t),result[0],len(t)**3)
