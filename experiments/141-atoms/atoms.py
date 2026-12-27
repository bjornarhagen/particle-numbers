"""Restrict ideal shell amplitudes to rings."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import comb, gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent

def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def sign_derivative(ell,m,z):
    # Three-term Legendre recurrence in ascending powers.
    older,poly = [],[F(1)]
    for i in range(1,ell+1):
        next_poly = [F(0)]+[v*(2*i-1)/i for v in poly]
        for j,v in enumerate(older):
            next_poly[j] -= (i-1)*v/i
        older,poly = poly,next_poly
    for _ in range(abs(m)):
        poly = [j*p for j,p in enumerate(poly) if j]
    value = sum(p*z**j for j,p in enumerate(poly))
    return int(value>0)-int(value<0)


def power(x,y,m):
    # Positive real rescalings of points do not alter ray crossings.
    u,v = 1,0
    for _ in range(abs(m)):
        u,v = x*u-y*v,x*v+y*u
    return u,v if m>=0 else -v


def wind(points,m,sign):
    if not sign:
        return "undefined"
    curve = [power(x,y,m) for x,y in points]
    count = 0
    for (x,y),(u,v) in zip(curve,curve[1:]+curve[:1],strict=True):
        det = x*v-y*u
        assert det or x*u+y*v>0
        if y<=0<v and det>0:
            count += 1
        if v<=0<y and det<0:
            count -= 1
    return count


def modes():
    points = []
    for quadrant in range(4):
        for j in range(16):
            x,y = 256-j*j,32*j
            for _ in range(quadrant):
                x,y = -y,x
            points.append((x,y))
    coarse = [power(1,1,j) for j in range(8)]
    for ell in range(8):
        for m in range(-ell,ell+1):
            a,b = [sign_derivative(ell,m,x) for x in (F(0),F(1,2))]
            alias = wind(coarse,m,a) if m==7 else ""
            yield ell,m,ell*(ell+1),m*m,a,b,wind(points,m,a),wind(points,m,b),alias


def insert(basis,values):
    for j,pivot in enumerate(values):
        if not pivot:
            continue
        if j not in basis:
            basis[j] = values
            return
        other = basis[j]
        values[:] = [other[j]*v-pivot*w for v,w in zip(values,other,strict=True)]
        content = gcd(*values)
        if content>1:
            values[:] = [v//content for v in values]


def restriction(degree,p,q):
    # Substitute x = -p y - q z in each homogeneous monomial.
    rows = [[] for _ in range(degree+1)]
    for x in range(degree+1):
        for y in range(degree+1-x):
            for i,row in enumerate(rows):
                a = i-y
                row.append(comb(x,a)*(-p)**a*(-q)**(x-a) if 0<=a<=x else 0)
    return rows


def shells():
    for n in range(1,9):
        for style in ("general","axis","repeat"):
            basis = defaultdict(dict)
            previous = 0
            for j in range(n+1):
                p = 0 if style=="repeat" else j
                q = j*j if style=="general" else 0
                for degree in (n-1,n-2):
                    for row in restriction(degree,p,q):
                        insert(basis[degree],row)
                current = len(basis[n-1])+len(basis[n-2])
                node = len(basis[1]) if n==2 else ""
                yield n,style,j+1,current,current-previous,n*n-current,node
                previous = current


def run():
    save("modes","ell m sphere ring sign0 sign_half w0 w_half sparse",modes())
    save("shells","n planes k rank gain missing node2",shells())


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
