"""A mode-based Mellin calculation on rectangles of fixed rescaled area."""

import csv
from decimal import Decimal as D, localcontext
from functools import cache
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
HALF = D("0.5")
SHIFT = D("0.125")
SHAPES = (D(1), D(2), D("1.01"), D(5))


def write(name, header, rows):
    with (HERE / name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def chi(k, d):
    if k == -20:
        return chi(-4, d) * chi(5, d)
    return {-4:(0,1,0,-1), -8:(0,1,0,1,0,-1,0,-1), 5:(0,1,-1,-1,1)}[k][d % abs(k)]


def counts():
    source = HERE / "lattice.csv"
    if not source.exists():
        source = HERE.parent / "84-shells" / "lattice.csv"
    with source.open() as f:
        upstream = list(csv.DictReader(f))
    table = []
    for n, old in zip(range(1,161), upstream, strict=True):
        assert n == int(old["shell"])
        limit = isqrt(n)
        axis = range(-limit, limit + 1)
        direct = [sum(a*a+c*b*b == n for a in axis for b in axis) for c in (1,2,5)]
        divisors = [d for d in range(1,n+1) if n % d == 0]
        expected = [4*sum(chi(-4,d) for d in divisors),
                    2*sum(chi(-8,d) for d in divisors),
                    sum(chi(-20,d)+chi(-4,d)*chi(5,n//d) for d in divisors)]
        if direct != expected or direct[:2] != [int(old["square"]), int(old["rectangle"])]:
            raise ArithmeticError(f"Mode count disagreement at {n}")
        table.append((n,*direct,*expected))
    return table


def phase(x):
    """Cosine and sine of a Decimal argument."""
    x %= 2*PI
    if x > PI:
        x -= 2*PI
    cosine, sine = a, b = D(1), x
    for i in range(2, 160, 2):
        a *= -x*x / (i*(i-1))
        b *= -x*x / (i*(i+1))
        cosine += a
        sine += b
        if abs(a)+abs(b) < D("1e-83"):
            break
    return cosine, sine


def length(x, y):
    return (x*x + y*y).sqrt()


def theta1(t):
    q = (-PI*t).exp()
    return 1 + 2*sum(q**(k*k) for k in range(1,19))


@cache
def heat(c, scale, grid):
    """Nonconstant terms. c=0 selects the one-dimensional reference only."""
    values = []
    for j in range(6*grid+1):
        u = scale * (D(j)/grid).exp()
        if c:
            values.append(theta1(u/c.sqrt())*theta1(u*c.sqrt()) - 1)
        else:
            values.append(theta1(u) - 1)
    return values


def side(samples, mass, rate, t, grid):
    """Integrate one heat trace. Pair its constant term with the opposite tail."""
    co, si = phase(t/grid)
    step = (rate/grid).exp()
    re, im = samples[0]/2, D(0)
    x, y = D(1), D(0)
    for value in samples[1:]:
        x, y = (co*x - si*y)*step, (co*y + si*x)*step
        re += x * value
        im += y * value
    # Half the origin plus the geometric sum of exp(-(rate+i*t)*j/grid).
    q = 1/step
    den = 1 - 2*q*co + q*q
    return (re-mass*(1-q*q)/(2*den))/grid, (im+mass*q*si/den)/grid


def completed(c, sigma, t, grid, gain=D(0)):
    forward = dual = heat(c, D(1), grid)
    if gain:
        assert c == 1
        forward = [a+gain*b for a,b in zip(forward,heat(c,D(4),grid),strict=True)]
        dual = [a+gain*b/4 for a,b in zip(dual,heat(c,D("0.25"),grid),strict=True)]
    denominator = 1 if c else 2
    a,b = side(forward,1+gain,sigma/denominator,t/denominator,grid)
    x,y = side(dual,1+gain/4,(1-sigma)/denominator,-t/denominator,grid)
    return a+x,b+y


def search():
    """Find sign changes on a uniform grid and bisect each bracket."""
    def value(t):
        return completed(D(0), HALF, t, 32)[0]

    left = D(0)
    previous = value(left)
    roots = []
    for step in range(1, 201):
        right = D(step) / 4
        current = value(right)
        if previous * current < 0:
            a, b = left, right
            for _ in range(110):
                mid = (a + b) / 2
                if previous * value(mid) > 0:
                    a = mid
                else:
                    b = mid
            roots.append(((a + b) / 2).quantize(D("1e-26")))
        left, previous = right, current
    assert len(roots) == 10
    return roots


def values(x, y):
    return tuple(format(z,".30e") if z else "0" for z in (x,y,length(x,y)))


def scaled(c, sigma, t, gain=D(0)):
    p,q = completed(c,sigma,t,24,gain)
    x,y = completed(c,sigma,t,32,gain)
    exp = (PI*t).exp()
    scale = ((exp+1/exp)/2).sqrt()
    error = scale*length(p-x,q-y)
    return *values(scale*x,scale*y),format(error,".6e") if error else "0"


def measurements(heights):
    for k, gamma in enumerate(heights,1):
        for c in SHAPES:
            for label,sigma,t in (("center",HALF,gamma),
                                  ("left",D(".3"),gamma), ("right",D(".7"),gamma),
                                  ("below",HALF,gamma-SHIFT), ("above",HALF,gamma+SHIFT)):
                yield k,c,label,sigma,t,*scaled(c,sigma,t)


def cutoffs(counts_table, c, t, massive):
    x = y = D(0)
    for row in counts_table:
        n, multiplicity = row[0],row[c]
        if multiplicity:
            value = (2+D(n)/65) if massive else D(n)/D(c).sqrt()
            co,si = phase(t*value.ln())
            weight = multiplicity/value.sqrt()
            x += weight*co
            y -= weight*si
        if n in (20,80,160):
            yield n,*values(x,y)


def controls(heights, table):
    for k,gamma in enumerate(heights,1):
        # Exact at the zeta zero denoted by k, rather than evaluated at its rounded t.
        yield "delete_exact",k,1,HALF,gamma,"",0,-4,0,4,""
        for c in (1,2):
            for massive in (False,True):
                kind = "massive" if massive else "finite"
                for n,x,y,r in cutoffs(table,c,gamma,massive):
                    yield kind,k,c,HALF,gamma,n,0,x,y,r,""
    target = PI/D(4).ln()
    for label,t in (("gain",target),("gain_shift",target+SHIFT)):
        for sigma in (D(".25"),HALF,D(".75")):
            for g in (D(0),D(2).sqrt(),D(2),2*D(2).sqrt()):
                yield label,"",1,sigma,t,"",g,*scaled(D(1),sigma,t,g)


def run():
    with localcontext() as ctx:
        ctx.prec = 80
        table = counts()
        heights = search()
        probes = list(measurements(heights))
        other = list(controls(heights,table))
        write("counts.csv","shell square rectangle five predicted_square predicted_rectangle predicted_five",table)
        write("zeros.csv","index c probe sigma t real imag magnitude grid_error",probes)
        write("controls.csv","kind index c sigma t cutoff gain real imag magnitude grid_error",other)
        print(f"105  {len(table)} shells, {len(probes)} spectral probes and {len(other)} controls.")


if __name__ == "__main__":
    run()
