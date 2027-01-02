"""Outward rational bounds for equally spaced lights. No large simulation."""
from fractions import Fraction as F
from ring_affinity import exp_bracket
from ring_merge import unmerged
from ring_late_limit import bounds, blend
from ring_independent_clock import errors

N, B, H = 30000, 240000, 750000
EPS, G = F(".00004"), F(1,10**9)
PI = F("3.14159265"),F("3.14159266")
SQ = F(".866025"),F(".866026")


def constants():
    def atan(x):
        a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(8))
        return a,a+x**17/17
    a,b = atan(F(1,5))
    c,d = atan(F(1,239))
    assert PI[0] < 16*a-4*d < 16*b-4*c < PI[1]
    assert SQ[0]**2 < F(3,4) < SQ[1]**2
    assert H%N == 0 and unmerged(B) < F(".00245")
    assert F(1,2)**30+F(2,3)**(H//N) < EPS and H//4 >= 30
    r = F(1,150)
    # e^r + e^-r - 2 <= r^2/(1-r^2/12)
    assert H*r*r/(1-r*r/12)-r*N/3 < -32
    assert 2*F(1,2)**32 < G


def decay(v):
    # Round before exponentiation to keep integer sizes small.
    d = 10**10
    j = v*d//1
    return 1/exp_bracket(F(j+1,d),75)[1],1/exp_bracket(F(j,d),75)[0]


def spectral(t,triple):
    assert F(t,N*N) >= F(".045")
    # For any k>=7, 12/pi < 4 and 4t/n^2 >= .18.
    a = F(".24") if 4*t*100 >= 24*N*N else F(".18")
    tail = F(4,7)*decay(49*a)[1]/(1-decay(15*a)[1])
    lo,hi = -tail,tail
    for k in ((2,4) if triple else (1,5)):
        l,r = [k*x/(2*N) for x in PI]
        scale = F(6 if triple else 2,N)
        L = scale*SQ[0]*(1-r*r/2)/r*decay(4*t*r*r)[0]
        U = scale*SQ[1]/l*decay(4*t*(l-l**3/6)**2)[1]
        if k > 3:
            L,U = -U,-L
        lo,hi = lo+L,hi+U
    return lo,hi


def certify(t,s,z,early_z):
    constants()
    assert t-1 > 2*H
    for triple,(x,y) in enumerate((s,z)):
        assert spectral(t+1,triple)[0] > x
        assert spectral(t-1-B,triple)[1]+unmerged(B) < y
    assert spectral(t-1-H-B,True)[1]+unmerged(B) < early_z
    return bounds(s,z,early_z,EPS,G)


LATE = (60000000,(F(".57105"),F(".57504")),(F(".11895"),F(".1227")),F(".12672"))


if __name__ == "__main__":
    i,a,m = certify(*LATE)
    u,v = (blend(F(1,4),j,m) for j in (i,a))
    x,y = F(".5875"),F(".6675")
    assert u[1]<x<y<v[0]
    print("independent signs, upper I and lower A",float(u[1]),float(v[0]))
    errs = errors(x,y,800,503)
    assert max(errs) < F(".01")
    print("800 launches, threshold 503", *map(float,errs))
