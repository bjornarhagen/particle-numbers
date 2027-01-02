"""A competing cubic fits three transformed lines exactly, then fails at the fourth."""
from fractions import Fraction as F
from optical_calibration import cross
from optical_ratios import line


def transform(t):
    a,b,c = [F(1,n**3) for n in (3,4,5)]
    x,y,z = [line(2,n) for n in (3,4,5)]
    # (v−x)/(v−z) = k(t−a)/(t−c)
    k = (y-x)*(b-c)/((y-z)*(b-a))
    return (x*(t-c)-k*z*(t-a))/((t-c)-k*(t-a))


if __name__ == "__main__":
    f = [line(2,n) for n in (3,4,5,6)]
    g = [transform(F(1,n**3)) for n in (3,4,5,6)]
    assert f[:3]==g[:3] and f[3]!=g[3]
    assert cross(f)!=cross(g)
    print("three exact matches, fourth miss",f[3]-g[3])
    # An unrestricted cubic polynomial calibration could also interpolate the fourth.
    inputs = [F(1,n**3) for n in (3,4,5,6)]
    def cubic(x):
        from math import prod
        return sum(y*prod((x-b)/(a-b) for b in inputs if b!=a) for a,y in zip(inputs,f))
    assert [cubic(x) for x in inputs]==f
    print("four exact matches with unrestricted polynomial interpolation")
