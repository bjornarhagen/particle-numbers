"""Check 149 by solving interpolation systems and grouping equivalent phases."""
from collections import Counter
import csv
from fractions import Fraction
from math import prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        yield from data


def check(data,*values):
    actual = next(data)
    assert actual==list(map(str,values)),(values,actual)


def inverse(nodes):
    # Gauss-Jordan elimination of the value map. Columns of the result
    # are the interpolants for single nonzero data values.
    n = len(nodes)
    eye = [[Fraction(i==j) for j in range(n)] for i in range(n)]
    value = [[x**j for j in range(n)] for x in nodes]
    rows = [v+e for v,e in zip(value,eye,strict=True)]
    for j in range(n):
        pivot = rows[j][j]
        assert pivot
        rows[j] = [v/pivot for v in rows[j]]
        for i in range(n):
            if i!=j:
                factor = rows[i][j]
                rows[i] = [v-factor*w for v,w in zip(rows[i],rows[j],strict=True)]
    result = [row[n:] for row in rows]
    for i in range(n):
        for j in range(n):
            assert sum(result[i][k]*value[k][j] for k in range(n))==eye[i][j]
    return result


def bound(nodes,inv):
    D = len(nodes)-1
    # For the interpolation polynomials the leading coefficient is
    # the reciprocal of the product of differences from all other nodes.
    for j,node in enumerate(nodes):
        assert inv[-1][j]*prod(node-t for t in nodes if t!=node)==1
    return sum(map(abs,inv[-1]))*max(1+t*t for t in nodes)**D


def stability(n,data,details):
    d = n-1
    for p in [10**j for j in range(5)]:
        nodes = [Fraction(j,p) for j in range(n)]
        inv = inverse(nodes)
        witness = [sum((-1)**(d-j)*x for j,x in enumerate(row)) for row in inv]
        lower = witness[-1]
        assert lower==sum(map(abs,inv[-1]))
        smaller = inverse(nodes[:-1])
        upper = bound(nodes,inv)+bound(nodes[:-1],smaller)
        integers = [prod(range(1,n))*x for x in witness]
        assert all(x.denominator==1 for x in integers)
        ratio = upper/lower
        check(data,n,p,lower,upper,ratio," ".join(map(str,integers)))
        assert lower>0 and ratio>1
        if p>=1000:
            assert ratio<Fraction(101,100)
        if n==8 and p==100:
            assert lower>2*10**12
        if details:
            print("149",n,p,float(lower),float(upper),float(ratio))


def uniform(n,data):
    d = n-1
    # The integral satisfies 2*I_d = (4d/(2d+1))*I_(d-1)
    # for I_d the uniform average of (1-z^2)^d over [-1,1].
    energy = prod(Fraction(2*i,2*i+1) for i in range(1,n))/2
    for k in range(1,n+2):
        counts = Counter(j%(2*k) for j in range(2*d+1))
        aliases = sum(t*(t-1) for t in counts.values())
        assert (aliases==0)==(k>=n)
        if k==n-1:
            assert aliases==2
        # sin(d theta) vanishes on each ray iff it vanishes at pi/k.
        measured = energy if d%k else 0
        check(data,n,k,aliases,energy,measured)


def angle(mode,N,quarter):
    # Quarter-shifting w is a positive phase of pi/2. With unit
    # amplitudes the squared magnitude is strictly decreasing in the
    # unsigned principal angle between v and the shifted w.
    raw = (4*mode+quarter*N)%(4*N)
    return min(raw,4*N-raw)


def phase(n,data):
    d = n-1
    records = ties = 0
    for N in (2*n-2,2*n,4*n):
        modes = range(1-n,n)
        obs = {(m,q):angle(m,N,q) for m in modes for q in (0,1)}
        for m in modes:
            r,s = [{t for t in modes if obs[m,q]==obs[t,q]} for q in (0,1)]
            both = r&s
            check(data,"pure",n,N,m,len(modes),len(r),len(s),len(both),
                  int(-m in r),int(-m in s),int(-m in both))
            assert -m in r
            assert both==({-d,d} if abs(m)==d and N==2*d else {m})
            if N==2*n and m:
                assert all(m*t>0 for t in s)
                ties += len(s)>1
            if N==4*n:
                assert s=={m}
            records += 1
        if d>=2:
            values = []
            for m in (-1,1):
                # Both degree-two modes are proportional to z*(x +/- i y).
                x,y,z = 1,0,0
                v = z*(x+1j*m*y)
                values.append((abs(v)**2,abs(v+v)**2,abs(v+1j*v)**2))
                check(data,"node",n,N,m,2,2,2,2,1,1,1)
                records += 1
            assert values[0]==values[1]==(0,0,0)
    assert (ties>0)==(n>=3)
    return records


def verify(details):
    bounds = read("stability","n p lower upper ratio coeffs")
    rays = read("uniform","n k aliases sphere measured")
    pairs = read("phase","case n N m intensity real quarter both same_r same_q same_both")
    ns = [*range(2,9),12]
    count = 0
    for n in ns:
        stability(n,bounds,details)
        uniform(n,rays)
        count += phase(n,pairs)
    assert all(next(data,None) is None for data in (bounds,rays,pairs))
    print("149 verified",5*len(ns),"inverse bounds,",sum(ns)+len(ns),
          "uniform designs and",count,"phase comparisons")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify("--details" in sys.argv)
