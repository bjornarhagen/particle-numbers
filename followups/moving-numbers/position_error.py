"""Stress one receiver position with exact polynomials and a continuum remainder."""
from fractions import Fraction as Q
from moments import phi, response, at, spatial
from triples import nodes, launch, dot, matrix, reader, inverse


def solve(pos,den=512,calibrate=False):
    e = Q(1,den)
    word = (1,0,0)
    a,c = response(launch(word,1,-1),launch(word,1,1))
    basis = [[at(f,s) for f in spatial(phi)] for s in pos]
    p = [e**2*a*r[0]+e**4*dot(c,r) for r in basis]
    row = reader(e,1)[2]
    if calibrate:
        old = [dot(row,r) for r in zip(*matrix)]
        row = [dot(old,r) for r in zip(*inverse(basis))]
    b = sum(map(abs,row))*Q(43,10**7)*e**6
    z = dot(row,p)
    return z,b


if __name__ == "__main__":
    z,b = solve(nodes)
    assert abs(z)+b < Q(1,10)
    print("nominal, central value and radius",f"{float(z):.9g}",f"{float(b):.5g}")
    for n in (10**8,10**9,10**10,10**11,10**12,10**13):
        pos = [nodes[0]+Q(1,n)]+nodes[1:]
        z,b = solve(pos)
        if n==10**12:
            assert z-b>Q(1,2)
        print("shift, third center and radius",f"{1/n:.0e}",f"{float(z):.8g}",f"{float(b):.5g}")
    for n in (100,1000,10**9,10**11):
        pos = [nodes[0]+Q(1,n)]+nodes[1:]
        z,b = solve(pos,calibrate=True)
        print("known shift and recalibrated absolute bound",f"{1/n:.0e}",f"{float(abs(z)+b):.5g}")
        assert abs(z)+b<Q(1,2)
