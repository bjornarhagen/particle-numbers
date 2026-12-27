"""Exact measurements of angular fields. Run with python run.py 149."""
import csv
from fractions import Fraction
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHELLS = (2,3,4,5,6,7,8,12)


def write(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        data = csv.writer(stream,lineterminator="\n")
        data.writerow(columns.split())
        data.writerows(rows)


def basis(D,p,j):
    # Coefficients of the j-th numerator in increasing powers of y.
    # Each term x^(D-i) y^i needs only the coefficient at position i.
    row = [1]
    for h in range(D+1):
        if h!=j:
            row = [-h*a+p*b for a,b in zip([*row,0],[0,*row],strict=True)]
    return row


def interpolate(D,p):
    rows = [basis(D,p,j) for j in range(D+1)]
    nodes = [Fraction(j,p) for j in range(D+1)]
    polynomials = []
    for j,row in enumerate(rows):
        denom = (-1)**(D-j)*factorial(j)*factorial(D-j)
        polynomials.append([Fraction(c,denom) for c in row])
    for e in range(D+1):
        # H(1,t) = t^e, equivalently H(x,y) = x^(D-e) y^e.
        for i in range(D+1):
            assert sum(t**e*poly[i] for t,poly in zip(nodes,polynomials,strict=True))==int(i==e)
    return rows


def upper(D,p):
    return (1+Fraction(D,p)**2)**D*Fraction((2*p)**D,factorial(D))


def bounds():
    for n in SHELLS:
        d = n-1
        for p in (1,10,100,1000,10000):
            rows = interpolate(d,p)
            interpolate(d-1,p)
            # F times d! has integer coefficients.
            coeffs = [sum(comb(d,j)*row[i] for j,row in enumerate(rows)) for i in range(n)]
            for j in range(n):
                measured = sum(c*Fraction(j,p)**i for i,c in enumerate(coeffs))
                assert measured==factorial(d)*(-1)**(d-j)
            assert coeffs[-1]==(2*p)**d
            low = Fraction(coeffs[-1],factorial(d))
            high = upper(d,p)+upper(d-1,p)
            yield n,p,low,high,high/low," ".join(map(str,coeffs))


def uniform():
    for n in SHELLS:
        d = n-1
        # Integrate (1-z^2)^d by expanding the binomial.
        radial = sum(Fraction((-1)**i*comb(d,i),2*i+1) for i in range(d+1))
        exact = radial/2
        for k in range(1,n+2):
            modes = range(-d,d+1)
            aliases = sum(i!=j and (i-j)%(2*k)==0 for i in modes for j in modes)
            # sin(d theta)^2 = (2 - exp(2id theta) - exp(-2id theta))/4.
            weights = {0:2,2*d:-1,-2*d:-1}
            keep = sum(w for freq,w in weights.items() if freq%(2*k)==0)
            yield n,k,aliases,exact,radial*keep/4


def phases():
    for n in SHELLS:
        d = n-1
        for N in (2*d,2*n,4*n):
            modes = set(range(-d,d+1))
            for m in sorted(modes):
                real = {q for q in modes if (q-m)%N==0 or (q+m)%N==0}
                quarter = {q for q in modes if (q-m)%N==0 or (q+m-N//2)%N==0}
                both = real&quarter
                assert both=={q for q in modes if (q-m)%N==0}
                yield ("pure",n,N,m,len(modes),len(real),len(quarter),len(both),
                       int(-m in real),int(-m in quarter),int(-m in both))
            if n>=3:
                # Degree two, m = +/-1, at z=0. P_2'(z) = 3z.
                # Only compare these two known modes. No normalization.
                for m in (-1,1):
                    yield "node",n,N,m,2,2,2,2,1,1,1


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    write("stability","n p lower upper ratio coeffs",bounds())
    write("uniform","n k aliases sphere measured",uniform())
    write("phase","case n N m intensity real quarter both same_r same_q same_both",phases())
