"""268 independent checks via ladder walks and identical-tail multiplicities."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import factorial, prod, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1<<80
NORM = [1,4,6,4,1]


def read(name):
    with (HERE/(name+".csv")).open(newline="") as file:
        rows = list(csv.DictReader(file))
    data = {row["name"]:row for row in rows}
    assert len(data) == len(rows)
    return data


def ladder(seven):
    # A temporary integer label counts the factors of 1/sqrt(2).
    # Retain just the parity after replacing each pair by 1/2.
    @cache
    def entry(i,j):
        total = Q(0)
        def visit(l,depth,num,steps):
            nonlocal total
            if l == i and depth in (1,3):
                c = (1 if depth == 3 else -3 if seven else -17)
                total += Q(c*num,1<<(steps//2)) if seven else c*num
            if depth < 3:
                visit(l,depth+1,num*(l-2),steps)
                if l < 4:
                    visit(l+1,depth+1,num*(l+1),steps+1)
                if l:
                    visit(l-1,depth+1,num*(5-l),steps+1)
        visit(j,0,1,0)
        return total*Q(5,24 if seven else 48)

    @cache
    def moved(word,i,j):
        return sum((entry(i,a)*(j==b)-entry(j,b)*(i==a)
                    for a,b in set(permutations(word))),Q(0))

    def dot(u,v):
        du = sum(u)
        if seven and (du-sum(v))%2:
            return Q(0)
        ans = Q(0)
        for i in range(5):
            for j in range(5):
                term = NORM[i]*NORM[j]*moved(u,i,j)*moved(v,i,j)
                ans += term/2 if seven and (i+j-du)%2 else term
        return ans/2
    return dot

def names(n):
    return list(combinations_with_replacement(range(5),n))


@cache
def real_data(r,seven):
    # Before applying the angular mask, index the form by the
    # unordered leading pair and the remaining ordered factors.
    basis = names(r)
    n = len(basis)
    assert n == {2:15,3:35,4:70,5:126}[r]
    idx = {name:i for i,name in enumerate(basis)}
    pair = names(2)
    dot = ladder(seven)
    two = [[dot(u,v) for v in pair] for u in pair]
    val = [[Q(0)]*n for _ in basis]
    for tail in names(r-2):
        count = factorial(r-2)//prod(factorial(q) for q in Counter(tail).values())
        weight = count*prod(NORM[i] for i in tail)
        ids = [idx[tuple(sorted(tail+u))] for u in pair]
        for a,i in enumerate(ids):
            for b,j in enumerate(ids):
                val[i][j] += weight*two[a][b]
    assert all(val[i][j] == val[j][i] for i in range(n) for j in range(n))
    return val


def entries(r,k,x,y):
    # Residues 4 mod 6 and 1 mod 3 take the negative imaginary sign.
    m,n = real_data(r,True),real_data(r,False)
    sums = [sum(row) for row in names(r)]
    for i,s in enumerate(sums):
        for j in range(i,len(sums)):
            t = sums[j]
            u = k*m[i][j]
            if (s-t)%2:
                assert not u
            z = u-n[i][j]
            if (s-t)%3 == 0:
                a,b = z,Q(0)
            else:
                a = z*x/2
                b = (1 if (s-t)%3==2 else -1)*z*y/2
            assert (i != j or not b)
            yield i,j,a,b

def verify(full):
    data, controls = read("bounds"),read("controls")
    def match(name,low,high=None):
        row = data.pop(name)
        assert Q(row["lower"]) == low and Q(row["upper"]) == (low if high is None else high),name
    def margin(name,u):
        row = controls.pop(name)
        assert Q(row["margin"]) == u and int(row["passed"]) == (u>0),name

    def inspect(name,r,sign,ratio=Q(1),x=Q(0),y=Q(0)):
        n = len(names(r))
        rows = [[] for _ in range(n)]
        checksum_r = checksum_i = Q(0)
        for i,j,a,b in entries(r,ratio,x,y):
            checksum_r += (1+j+i*n)*a
            checksum_i += (1+j+i*n)*b
            rows[i].append((a.numerator*GRID//a.denominator,b.numerator*GRID//b.denominator))
        match(name+"_real",checksum_r)
        match(name+"_imag",checksum_i)
        assert all(len(row)==n-i for i,row in enumerate(rows))

        pivots = []
        while rows:
            size = len(rows)
            for row in rows:
                a,b = row[0]
                assert b == 0
                row[0] = (a-2*size*sign,0)
            col = rows.pop(0)
            p = col[0][0]
            pivots.append(p)
            if p <= 0:
                break
            for j,row in enumerate(rows,1):
                a,b = col[j]
                for l,(u,v) in enumerate(row):
                    c,d = col[j+l]
                    row[l] = ((p*u-a*c-b*d)//p,(p*v+b*c-a*d)//p)
        val = Q(min(pivots),GRID)
        match(name+"_length",len(pivots))
        match(name+"_pivot",val)
        margin(name,sign*val)
        if full:
            print(name,"checked",len(pivots),"pivots")

    def enclosure(x):
        lo = isqrt(x.numerator*GRID**2//x.denominator)
        top = isqrt((x.numerator*GRID**2-1)//x.denominator)+1
        return Q(lo,GRID),Q(top,GRID)

    # The order-two angular columns on either set are the three
    # directions (u, sqrt(3)*v) once or twice. Verify the design
    # contrast after decomposing the cubic basis by frequency.
    u,v = (1,Q(-1,2),Q(-1,2)),(0,Q(1,2),Q(-1,2))
    assert sum(u)==sum(v)==sum(x*y for x,y in zip(u,v))==0
    assert sum(x*x for x in u)==3*sum(y*y for y in v)==Q(3,2)
    K,V = {},{}
    for key in ("axis7","axis4"):
        seven = key == "axis7"
        h2 = Q(1,3 if seven else 5)
        g2 = Q(9,4)*h2*(1-h2)**2
        if seven:
            # Only z^3, z(x²+y²) and the two second harmonics
            # survive opposite azimuth averaging. x² and xy have
            # coefficient h(1-h²)/2 in their second harmonics.
            assert h2*(1-h2)**2/(4*g2)==Q(1,9)
        else:
            # The two frequency-three columns have the same value
            # at all three azimuths, frequency one vanishes.
            assert 4*h2==1-h2
            for x,y in zip(u,v):
                assert x**3-9*x*y*y==1 and x*x*y-y**3==0
            assert h2*(1-h2)**2/g2==Q(4,9)
        w = ([-Q(15,4),Q(0),Q(0),Q(0),Q(15,4)] if seven else
             [-Q(3,4),Q(3,2),Q(0),-Q(3,2),Q(3,4)])
        for m,z in enumerate(w,-2):
            assert z==Q(5*(m**3-m),8)-(0 if seven else Q(3*m,2))
        M = max(w)
        diff = [(w[j+1]-w[j])**2*Q((j+1)*(4-j),4) for j in range(4)]
        assert diff == diff[::-1]
        L2 = diff[0]+diff[1]+diff[2]
        match(key+"_range",M)
        match(key+"_L2",L2)
        if not seven:
            margin("score_is_not_derivative",L2-M*M)

        K[key] = [Q(15,4)+z for z in enclosure(Q(16,9)*L2/g2)]
        V[key] = Q(225,8)+Q(4)*M*M/(g2*Q(3,4))
        match(key+"_K",*K[key])
        match(key+"_V",V[key])
        radii = [z+t/1000 for z,t in zip(enclosure(16*V[key]/120000),K[key])]
        match(key+"_radius",*radii)
        margin(key+"_confidence",(Q(1,5) if seven else Q(11,100))-radii[1])
    margin("K_better",K["axis7"][0]-K["axis4"][1])
    margin("V_better",V["axis7"]-V["axis4"])
    total = Q(1)
    for j in range(11,0,-1):
        total = 1+8*total/j
    margin("tail",total-1200)
    margin("margin",2-Q(8,15)-Q(5,4))
    margin("fidelity",2-Q(128,75)/(Q(4,3)*Q(59,60)))
    margin("error",Q(9,25)**2-Q(1,8))
    margin("angle",Q(5*31*63,4*32*16)**2*Q(512,513)**3-16)

    inspect("square",2,-1)
    inspect("ratio77",3,1,Q(".77"))
    inspect("ratio76",3,-1,Q(".76"))
    for r in [2,3,4]:
        inspect("west"+str(r),r,-1,x=Q(-1))
        if r<4:
            inspect("east"+str(r),r,1 if r==3 else -1,x=Q(1))
    inspect("origin",5,1)
    inspect("start",5,1,x=Q(1))

    pts = [(Q(1024-j*j,1024+j*j),Q(64*j,1024+j*j)) for j in range(20)]
    assert all(x*x+y*y==1 for x,y in pts)
    assert pts[-1][0]<Q(1,2)
    margin("coverage",Q(3*19**2-1024,1024))
    prev = pts[0]
    for j,((a,b),(c,d)) in enumerate(zip(pts,pts[1:])):
        det = a*d-b*c
        assert det>0
        x,y = (d-b)/det,(a-c)/det
        assert a*x+b*y==c*x+d*y==1
        assert a*y-b*x>0 and x*d-y*c>0
        if j:
            assert prev[0]*b-prev[1]*a>0
        inspect("tangent"+str(j),5,1,x=x,y=y)
        prev = x,y
    inspect("last",5,1,x=c,y=d)
    assert not controls and not data
    print("268 verified 30 matrices and design, confidence and ambiguity bounds")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--details",action="store_true")
    verify(p.parse_args().details)
