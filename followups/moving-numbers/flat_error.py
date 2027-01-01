"""Position and averaging errors on the two plateaus."""
from itertools import product
from fractions import Fraction as Q
from plateau import row, points, rows
from triples import launch
from moments import area, prim


def polynomial_caps(side):
    basis = [launch(tuple(int(k==j) for k in range(3)),1,side) for j in range(3)]
    def coefficients(w):
        return sum(abs(area(p,*w)) for p in basis)
    local = [Q(-side,2),side]
    m = coefficients([])
    b = coefficients([local])
    c = coefficients([local,local])/2
    B,C = Q(0),Q(0)
    for f,g,h in product(basis,repeat=3):
        B += abs(area(f,g,prim(h)))
        C += abs(area(f,g,h))
    return m,b,c,B,C


m,b,c,B,C = polynomial_caps(1)
assert (m,b,c)==polynomial_caps(-1)[:3]
B1,C1 = polynomial_caps(-1)[3:]
D1 = 2*m*m+2*m*b
D2 = 2*m*m+4*m*b+2*m*c+b*b


def slope(s):
    # The flat parts are allowed to move by at most 1e-6 in either direction.
    f,F,J,_,_ = row(s+Q(1,10**6))
    return (f*m*(B+B1)/128+F*m*(C+C1)/512
            +f*F*(2*D2-row(s-Q(1,10**6))[1]*D1)/512)


def cost():
    # After removing N²/epsilon^4 each receiver weight is affine in epsilon².
    # Extrapolate to epsilon = 0 and use convexity to cover the full range.
    lo,hi = Q(1,2048),Q(1,1024)
    for v,w in zip(rows(lo),rows(hi)):
        a = [x*lo**4 for x in v]
        u = [x*hi**4 for x in w]
        t = [(4*x-y)/3 for x,y in zip(a,u)]
        yield (max(sum(map(abs,z)) for z in (t,u)),
               max(sum(abs(x)*slope(s) for x,s in zip(z,points)) for z in (t,u)))


if __name__ == "__main__":
    print("area and moment bounds",m,b,c,B,C,D1,D2)
    for a,t in cost():
        print("weight and slope bounds",float(a),float(t))
