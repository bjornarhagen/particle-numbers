"""A window on the one-plateau design can imitate a shift."""
from fractions import Fraction as Q
from plateau import row, points, r, rows, dot
from moments import response
from triples import launch


def sample(position,width):
    # A common uniform average of the retained shapes. Exact for piecewise cubics.
    parts = [row(position+u) for u in (-width,0,width)]
    return [(a+4*b+c)/6 for a,b,c in zip(*parts)]


def trial(width,d=4096):
    e = Q(1,d)
    g = launch((1,0,0),1,-1)
    h = launch((1,0,0),1,1)
    c,v = response(g,h)
    signals = [e*e*c*x[0]+e**4*dot(x,v) for x in (sample(s,width) for s in points)]
    values = [dot(w,signals) for w in rows(e)]
    return values


if __name__=="__main__":
    expected = -392*r*r/3
    nominal = trial(0)
    wide = trial(r)
    radius = Q(26,10**6)*46*10**8/4096**2
    assert abs(nominal[2])+radius<Q(1,2)
    assert wide[2]+radius < -Q(1,2)
    assert wide[2]-radius > -Q(3,2)
    print("third center and radius",float(wide[2]),float(radius))
    print("limiting error",expected)
    for k in range(17):
        width = k*r/16
        x,y,z = trial(width)
        corrected = z+196*width**2/3*(y/14+2*x)
        assert abs(corrected)<Q(1,10**6)
    print("matched width corrections",17)
