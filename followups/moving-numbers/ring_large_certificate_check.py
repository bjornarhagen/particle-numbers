"""Compare finite sums with enclosures. Check the decision by direct binomial sums."""
from math import comb
from fractions import Fraction as F
from ring_first_meeting import heat
from ring_large_certificate import spectral, LATE, N, H, B
from ring_independent_clock import errors


def tails(x,y,m,j):
    def count(p,k):
        return comb(m,k)*p.numerator**k*(p.denominator-p.numerator)**(m-k)
    return (F(sum(count(x,k) for k in range(j,m+1)),x.denominator**m),
            F(sum(count(y,k) for k in range(j)),y.denominator**m))


if __name__ == "__main__":
    t = LATE[0]
    for time in (t+1,t-1-B,t-1-B-H):
        for z in (False,True):
            s = heat(N,N//3,time,not z)*(3 if z else 1)
            lo,hi = spectral(time,z)
            assert lo < s < hi
    args = F(".5875"),F(".6675"),800,503
    assert tails(*args) == errors(*args)
    print("six finite mode sums inside brackets and both binomial tails reproduced")
