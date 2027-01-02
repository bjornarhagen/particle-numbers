"""Uniformized walks with six proposals per step. Verify the tag and reversal identities."""
from itertools import product
from fractions import Fraction as F
from ring_clock_laws import steps, SCALE


def check(n):
    pairs = list(product(range(n),repeat=2))
    s = p = [1]*n
    z = {ij:1 for ij in pairs}
    rev = dict(z)
    scale = 1
    g,h = steps(n,0,61),steps(n,1,61)
    for k in range(61):
        i,a = next(g)[1],next(h)[1]
        for x,y in pairs:
            # If the first merger reverses, rev counts the entire two- or three-particle event.
            two = F(s[x]+s[y]+s[x-y]-3*z[x,y],2)
            for q,r in ((i,scale-z[x,y]-two), (a,scale-(z[x,y]+two+rev[x,y])/2)):
                assert 0 <= F(r,scale)-F(q[x][y],SCALE) <= F(2*k,SCALE)
        z1,r1 = {},{}
        for x,y in pairs:
            u = [(x-1,y-1),(x+1,y),(x,y+1)]
            co = [d for d,active in ((y,x==0),(x,y==0),(-x,x==y)) if active]
            for dest,src in ((z1,z),(r1,rev)):
                dest[x,y] = (3-len(co))*src[x,y]+sum(src[j%n,l%n] for j,l in u)
            # Survivor at zero reverses. The untouched third advances right.
            r1[x,y] += sum(p[-d] for d in co)
        z,rev = z1,r1
        s,p = ([s[j-1]+s[(j+1)%n]+(4-(j==0))*s[j] for j in range(n)],
               [2*p[j-1]+(4-(j==0))*p[j] for j in range(n)])
        scale *= 6


if __name__ == "__main__":
    for n in (3,4,6,9):
        check(n)
    print("tagged identities for each relative placement, 0 to 60 proposals")
