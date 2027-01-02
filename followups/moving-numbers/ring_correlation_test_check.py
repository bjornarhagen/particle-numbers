"""Enumerate every monotone window and sum both tails without recurrence."""
from itertools import combinations_with_replacement
from math import comb
from fractions import Fraction as F
from ring_correlation_test import MID
from ring_independent_clock import errors
from ring_first_meeting import heat
from ring_large_certificate import spectral, B, H, N


if __name__ == "__main__":
    for hi,w,lo in combinations_with_replacement((1,2,3),3):
        for k in (1,F(3,2)):
            left = int(lo==1)+k*int(hi==3)
            right = max(int(hi==1),k*int(lo==3))
            assert 0 <= left <= int(w==1)+k*int(w==3) <= right <= k
    t = MID[0]
    for time in (t+1,t-1-B,t-1-B-H):
        for z in (False,True):
            val = heat(N,N//3,time,not z)*(3 if z else 1)
            x,y = spectral(time,z)
            assert x < val < y
    results = []
    for a,js in ((581,range(594,961)),(655,range(594))):
        results.append(F(sum(comb(960,j)*a**j*(1000-a)**(960-j) for j in js),1000**960))
    assert tuple(results) == errors(F(".581"),F(".655"),960,594)
    print("all monotone windows, six spectral sums and both exact tails")
