"""Bivariate Taylor coefficients for two unit perpendicular input currents."""
from fractions import Fraction as Q
from math import comb


def series(n):
    # Store one vector for each s^i y^j coefficient of the two currents.
    r, l = {(0,0): (1,0,0)}, {(0,0): (0,1,0)}
    zero = (0,0,0)
    for k in range(n):
        for i in range(k+1):
            j = k-i
            v = [Q(0)]*3
            for a in range(i+1):
                for b in range(j+1):
                    x,y,z = r.get((a,b),zero)
                    u,w,t = l.get((i-a,j-b),zero)
                    v[0] += y*t-z*w
                    v[1] += z*u-x*t
                    v[2] += x*w-y*u
            r[i,j+1] = tuple(q/(j+1) for q in v)
            l[i+1,j] = tuple(q/(i+1) for q in v)
    for data in (r,l):
        for (i,j),v in data.items():
            assert sum(x*x for x in v) <= comb(i+j,i)**2
    return r,l


def third(r,a,b,k):
    return sum(v[2]*a**(i+1)*b**j*k**(i+j)/(i+1)
               for (i,j),v in r.items())


if __name__ == "__main__":
    n = 16
    r,l = series(n)
    assert r[0,1] == (0,0,1)
    assert r[2,1][2]/3 == r[0,3][2] == -Q(1,6)
    for (i,j),v in r.items():
        if j:
            assert tuple(Q(x,i+1) for x in v) == tuple(Q(x,j) for x in l[i+1,j-1])
            assert v[2] == 0 or (i%2==0 and j%2==1)
    k = Q(1,5)
    for a in range(-2,3):
        for b in range(-2,3):
            q = Q(abs(a)+abs(b))*k
            c = third(r,a,b,k)
            assert c == third(r,b,a,k) == -third(r,-a,b,k)
            if a*b==0:
                assert c == 0
    c = third(r,1,1,k)
    err = (2*k)**(n+1)/(1-2*k)
    assert c+err < k and c-err > 0
    print("order, response and absolute tail bound", n, f"{float(c):.10f}", f"{float(err):.3g}")
