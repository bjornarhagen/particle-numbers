"""Same sign vs mixed launches. Limits and finite probability envelopes."""
from fractions import Fraction as F
from ring_first_meeting import continuum


def limits(u,c=F(1,4)):
    s,z = continuum(1/3,u,True),3*continuum(1/3,u,False)
    mix = 1-s/2
    i = c*(1-3*s/2+z/2) + (1-c)*mix
    a = c*(1-3*s/4-z/4) + (1-c)*mix
    return i,a


def bounds(s,z,early_z,eps,g):
    lo,hi = s
    x,y = z
    # Every pair is a (lower, upper) enclosure of a probability.
    i = 1-3*hi/2+x/2, 1-3*lo/2+y/2
    v = early_z-x+eps
    a = 1-3*hi/4-y/4-v/2, 1-3*lo/4-x/4
    mix = 1-hi/2-g-2*eps, 1-lo/2+g+eps
    return i,a,mix


def blend(c,p,q):
    return tuple(c*x+(1-c)*y for x,y in zip(p,q))


if __name__ == "__main__":
    for u in (1/50,1/15,1/10,1/5):
        i,a = limits(u)
        assert a>i
        print("u, I, A, gap",u,i,a,a-i)
    assert abs(limits(1/15)[0]-.586572)<1e-6
    assert abs(limits(1/15)[1]-.671340)<1e-6
