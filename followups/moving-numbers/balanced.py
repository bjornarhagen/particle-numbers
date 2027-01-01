"""A balanced pair leaves a cubic displacement in the reciprocal model."""
from fractions import Fraction as Q


def times(p, *rest):
    for r in rest:
        a = [Q(0)]*(len(p)+len(r)-1)
        for i, v in enumerate(p):
            for j, w in enumerate(r):
                a[i+j] += v*w
        p = a
    return p


def anti(p):
    return [Q(0)]+[Q(x,i+1) for i,x in enumerate(p)]


def integral(*args):
    return sum(anti(times(*args)))


def coefficients(f,g):
    F, G = anti(f), anti(g)
    A, M = sum(F), sum(G)
    B, C = integral(g,g,G), integral(g,g,g)
    K = integral(anti(anti(g)))
    # H(2-s) = (2-s)M minus the first moment of g.
    tail = [2*M-integral(g,[0,1]), -M]
    w3 = (A**3*K/3-A*M**3/3-4*B*integral(F)-C*integral(anti(F)))/128
    p3 = -w3-integral(F,F,F,tail)/192
    return A*M/4, w3, p3


phi = [0,0,16,-32,16]
zero = times(phi,[1,-2])
assert integral(zero) == 0 and integral(zero,zero)>0
assert integral(anti(zero)) == Q(4,105)
assert integral(zero,zero,anti(zero)) == Q(512,328185)
for a,f in enumerate((phi,zero)):
    for b,g in enumerate((phi,zero)):
        w1,w3,p3 = coefficients(f,g)
        assert w3 and p3
        assert coefficients(f,[0]) == coefficients([0],g) == (0,0,0)
        print("balanced flags, w1, w3, integrated p3",a,b,w1,w3,p3)
assert coefficients(zero,zero)[1] == -Q(64,34459425)

# Absolute coefficient sums at radius 1/2 for two balanced inputs.
r, cap, slope = Q(1,2), Q(2,5), Q(5,2)
w, wt = r*cap**2/2, r*cap**2
assert w==Q(1,25) and wt==Q(2,25)
assert Q(3,10)+r*(wt*cap+w*slope) < cap
assert Q(3,10)+r*w*cap/2 < cap and 2+r*w*cap < slope
e = Q(1,2048)
_,w3,p3 = coefficients(zero,zero)
for bound,coefficient in ((w,w3),(wt,p3)):
    ratio = bound*(e/r)**5/abs(coefficient*e**3)
    assert ratio<1
    print("max tail relative to cubic",f"{float(ratio):.4f}")
