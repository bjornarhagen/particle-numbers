"""268. Exact finite designs, directional tensor forms and signed Schur bounds."""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement as words, product
from math import comb, factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 2**80
LEVELS = range(5)
G = tuple(comb(4,j) for j in LEVELS)


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def scores(D):
    # K7 is in the temporary basis 2^(j/2) v_j. K4 uses v_j itself.
    a = [[F(0)]*5 for _ in LEVELS]
    for j in LEVELS:
        a[j][j] = F(j-2)
        if j < 4:
            a[j+1][j] = F(j+1, 2 if D == 6 else 1)
        if j > 0:
            a[j-1][j] = F(5-j)
    c = mul(a,mul(a,a))
    linear, divisor = (3,24) if D == 6 else (17,48)
    w = [[5*(c[i][j]-linear*a[i][j])/divisor for j in LEVELS] for i in LEVELS]
    return w, mul(w,w)


def form(D):
    w, w2 = scores(D)
    raw = {}
    for a,b,c,d in product(LEVELS, repeat=4):
        p = a+b-c-d
        if D == 6 and p % 2:
            continue
        value = ((w2[a][c]*(b==d)+w2[b][d]*(a==c))/2-w[a][c]*w[b][d])*G[a]*G[b]
        if D == 6:
            value *= F(2)**(p//2)
        raw[a,b,c,d] = value

    @cache
    def entry(u,v):
        if len(u)==2:
            return sum((raw.get((a,b,c,d),F(0)) for a,b in {u,u[::-1]}
                         for c,d in {v,v[::-1]}), F(0))
        total = F(0)
        for j in set(u).intersection(v):
            l, r = u.index(j), v.index(j)
            total += G[j]*entry(u[:l]+u[l+1:],v[:r]+v[r+1:])
        return total
    return entry

@cache
def blocks(r,k):
    seven, four = form(6),form(3)
    states = list(words(LEVELS,r))
    assert len(states) == comb(r+4,4)
    a = []
    for u in states:
        row = []
        for v in states:
            p = sum(u)-sum(v)
            z = x = y = F(0)
            for D, val in ((6,k*seven(u,v)), (3,-four(u,v))):
                if p%D == 0:
                    z += val
                if (p-4)%D == 0:
                    x += val/2
                    y -= val/2
                if (p+4)%D == 0:
                    x += val/2
                    y += val/2
            row.append((z,x,y))
        a.append(row)
    for i,row in enumerate(a):
        for j,(u,x,y) in enumerate(row):
            assert (u,x,-y) == a[j][i]
    return a


def certify(name,r,k,x,y,positive,note,test):
    # The lower bound uses -2n on the diagonal, upper uses +2n.
    h = blocks(r,k)
    n = len(h)
    real, imag = [[0]*n for _ in h], [[0]*n for _ in h]
    sr = si = F(0)
    for i in range(n):
        for j in range(i,n):
            p,b,c = h[i][j]
            re, im = p+x*b,y*c
            sr += (i*n+j+1)*re
            si += (i*n+j+1)*im
            real[i][j],imag[i][j] = (re*S)//1,(im*S)//1
    note(name+"_real",sr)
    note(name+"_imag",si)

    direction = -1 if positive else 1
    pivots = []
    for l in range(n):
        for i in range(l,n):
            real[i][i] += direction*2*(n-l)
        p = real[l][l]
        assert not imag[l][l]
        pivots.append(p)
        if p <= 0:
            break
        for i in range(l+1,n):
            a,b = real[l][i],imag[l][i]
            ri,ii = real[i],imag[i]
            for j in range(i,n):
                c,d = real[l][j],imag[l][j]
                ri[j] += (-a*c-b*d)//p
                ii[j] += (b*c-a*d)//p
    note(name+"_length",len(pivots))
    smallest = F(min(pivots),S)
    note(name+"_pivot",smallest)
    test(name, -direction*smallest)

def designs():
    # On z=1 use azimuthal coordinates (x,sqrt(3)*y).
    axes = [(F(1),F(0)),(F(-1,2),F(1,2)),(F(-1,2),F(-1,2))]
    def fit(poly,D):
        b = [F(0)]*4  # real and sqrt(3) pieces of the two contrasts
        for x,y in axes:
            for (i,j),c in poly.items():
                m = i+j
                if D==6 and m%2:
                    continue  # exact pair average
                tilt = 2**(m//2) if D==6 else 2**m
                f = c*x**i*y**j*tilt
                b[j%2] += f*(x*x-3*y*y)*3**(j//2)
                b[2+(j+1)%2] += f*2*x*y*3**((j+1)//2)
        assert b[1] == b[3] == 0
        factor = F(-4,9*(2 if D==6 else 4))
        return (factor*b[0],factor*b[2])

    for i in range(4):
        for j in range(4-i):
            assert fit({(i,j):1},6) == (F((j==2 and i==0)-(i==2 and j==0),3),
                                        F(-int((i,j)==(1,1)),3))
    cubics = [
        {(0,0):2,(2,0):-3,(0,2):-3},
        {(1,0):4,(3,0):-1,(1,2):-1},
        {(0,1):4,(2,1):-1,(0,3):-1},
        {(3,0):1,(1,2):-3}, {(2,1):3,(0,3):-1},
        {(2,0):1,(0,2):-1}, {(1,1):2}]
    for j,poly in enumerate(cubics):
        assert fit(poly,3) == (F(-2*(j==5),3),F(-2*(j==6),3))
    for m in range(-2,3):
        assert 5*(m**3-m)-12*m == 5*m**3-17*m


def sqrt_range(x):
    t = isqrt((x*S*S)//1)
    return F(t,S), F(t+(t*t<x*S*S),S)

def main():
    bounds, tests = {}, {}
    def note(name,u,v=None):
        assert name not in bounds
        bounds[name] = (u,u if v is None else v)
    def test(name,margin):
        assert name not in tests
        tests[name] = (margin,int(margin>0))

    designs()
    K,V = {},{}
    for D in (3,6):
        key = f"axis{D+1}"
        w = [F(5*m**3-(17 if D==3 else 5)*m,8) for m in range(-2,3)]
        assert w == [-v for v in reversed(w)]
        M = max(map(abs,w))
        L2 = (w[1]-w[0])**2+3*(w[2]-w[1])**2
        note(key+"_range",M)
        note(key+"_L2",L2)
        if D==3:
            test("score_is_not_derivative",L2-M**2)
        h2 = F(1,5 if D==3 else 3)
        g2 = F(9,4)*h2*(1-h2)**2
        K[D] = tuple(F(15,4)+z for z in sqrt_range(16*L2/(9*g2)))
        V[D] = 2*F(15,4)**2+16*M*M/(3*g2)
        note(key+"_K",*K[D])
        note(key+"_V",V[D])
        scale = sqrt_range(V[D]/7500)
        radii = [u/1000+v for u,v in zip(K[D],scale)]
        note(key+"_radius",*radii)
        test(key+"_confidence", (F(11,100) if D==3 else F(1,5))-radii[1])
    test("K_better",K[6][0]-K[3][1])
    test("V_better",V[6]-V[3])
    test("tail",sum(F(8**i,factorial(i)) for i in range(12))-1200)

    test("margin",2-(F(8,15)+F(4,5)*F(5,4)**2))
    test("fidelity",2-4*F(8,15)*F(4,5)/(F(4,3)*(F(8,15)+F(9,20))))
    test("error",(1-2*F(32,100))**2-F(1,8))
    test("angle",(F(5,4)*F(31,32)*F(63,16))**2/(1+F(1,512))**3-16)

    for name,r,k,x,sign in [
            ("square",2,F(1),0,False), ("ratio76",3,F(19,25),0,False),
            ("ratio77",3,F(77,100),0,True),
            ("east2",2,F(1),1,False), ("west2",2,F(1),-1,False),
            ("east3",3,F(1),1,True), ("west3",3,F(1),-1,False),
            ("west4",4,F(1),-1,False)]:
        certify(name,r,k,F(x),F(0),sign,note,test)

    def at(u):
        return (1-u*u)/(1+u*u),2*u/(1+u*u)
    steps = [F(j,32) for j in range(20)]
    vertices = [("origin",F(0),F(0)),("start",*at(steps[0]))]
    for j,(u,v) in enumerate(zip(steps,steps[1:])):
        x,y = (1-u*v)/(1+u*v),(u+v)/(1+u*v)
        a,b = at(u)
        c,d = at(v)
        assert a*a+b*b == c*c+d*d == 1
        assert a*x+b*y == c*x+d*y == 1
        assert x*d-y*c > 0 and a*y-b*x > 0
        vertices.append((f"tangent{j}",x,y))
    vertices.append(("last",*at(steps[-1])))
    test("coverage",3*steps[-1]**2-1)
    for name,x,y in vertices:
        certify(name,5,F(1),x,y,True,note,test)

    for name,table,fields in [("bounds",bounds,"name lower upper"),
                              ("controls",tests,"name margin passed")]:
        with (ROOT/(name+".csv")).open("w",newline="") as f:
            out = csv.writer(f,lineterminator="\n")
            out.writerow(fields.split())
            out.writerows((k,*v) for k,v in table.items())
    print("268 misses", [k for k,v in tests.items() if not v[1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
