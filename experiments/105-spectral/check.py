"""Rebuild the spectra with a midpoint rule and Euler–Maclaurin products."""

from cmath import exp, log
from collections import Counter
import csv
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product
from math import cosh, factorial, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
GRID = 36
HALF = D(".5")
SHAPES = (D(1),D(2),D("1.01"),D(5))
BERNOULLI = (1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6)


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def character(k,n):
    positive = {-4:{1}, -8:{1,3}, 5:{1,4}, -20:{1,3,7,9}}
    negative = {-4:{3}, -8:{5,7}, 5:{2,3}, -20:{11,13,17,19}}
    x = n % abs(k)
    return int(x in positive[k]) - int(x in negative[k])


def check_counts():
    rows = read("counts.csv")
    path = "lattice.csv" if (HERE/"lattice.csv").exists() else "../84-shells/lattice.csv"
    original = read(path)
    assert len(rows) == len(original) == 160
    for c,key in ((1,"square"),(2,"rectangle"),(5,"five")):
        tally = Counter(a*a+c*b*b for a,b in product(range(-13,14), repeat=2))
        expected = Counter()
        for d in range(1,161):
            for j in range(1,161//d+1):
                if c == 5:
                    expected[j*d] += character(-20,d) + character(-4,d)*character(5,j)
                else:
                    expected[j*d] += (4//c)*character(-4*c,d)
        for n,(r,u) in enumerate(zip(rows,original,strict=True),1):
            assert int(r["shell"]) == n == int(u["shell"])
            assert int(r[key]) == tally[n] == int(r["predicted_"+key]) == expected[n]
            if c != 5:
                assert int(u[key]) == tally[n]


@cache
def circle_constant():
    # Independent value of pi from Machin's identity.
    def arctan(x):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(66))
    return 16*arctan(1/D(5)) - 4*arctan(1/D(239))


def gaussian(t):
    """One-dimensional sum using ratios of consecutive Gaussian terms."""
    q = (-circle_constant()*t).exp()
    result, term = D(1), q
    ratio = q**3
    while term > D("1e-80"):
        result += 2*term
        term *= ratio
        ratio *= q*q
    return result


@cache
def heat_midpoints(c,scale):
    radius = c.sqrt()
    vals = []
    for j in range(7*GRID):
        t = scale*((j+HALF)/GRID).exp()
        vals.append(gaussian(t*radius)*gaussian(t/radius) - 1)
    return vals


def complex_product(z,w):
    x,y = z
    u,v = w
    return x*u-y*v, x*v+y*u


def half_step(rate,t):
    a = (rate/(2*GRID)).exp()
    x = t/(2*GRID)
    y = -x*x
    co = 1+sum(y**j/factorial(2*j) for j in range(1,33))
    si = x*(1+sum(y**j/factorial(2*j+1) for j in range(1,33)))
    return co*a,si*a


def half_integral(vals,rate,t,mass):
    z = half_step(rate,t)
    ratio = complex_product(z,z)
    # At the half-grid offset the exponential tail is 1/(z-1/z).
    x,y = z
    norm = x*x+y*y
    x,y = x-x/norm, y+y/norm
    den = x*x+y*y
    real,imag = -mass*x/den, mass*y/den
    for v in vals:
        real += z[0]*v
        imag += z[1]*v
        z = complex_product(ratio,z)
    return real,imag


def midpoint(c,sigma,t,gain):
    left = right = heat_midpoints(c,D(1))
    if gain:
        high = heat_midpoints(c,D(4))
        low = heat_midpoints(c,D(".25"))
        left = [x+y*gain for x,y in zip(left,high,strict=True)]
        right = [x+y*gain/4 for x,y in zip(right,low,strict=True)]
    a,b = half_integral(left,sigma,t,1+gain)
    u,v = half_integral(right,1-sigma,-t,1+gain/4)
    p = (circle_constant()*t).exp()
    factor = ((p+1/p)/2).sqrt()/GRID
    return (a+u)*factor,(b+v)*factor


def hurwitz(s,offset):
    n = 160
    x = n+offset
    ans = sum((k+offset)**(-s) for k in range(n))
    tail = .5+x/(s-1)
    term = s/x
    for j,b in enumerate(BERNOULLI,1):
        tail += b*term/factorial(2*j)
        term *= (s+2*j-1)*(s+2*j)/x**2
    return ans + tail*x**(-s)


@cache
def L(s,k):
    if k == 1:
        return hurwitz(s,1)
    period = abs(k)
    return period**(-s)*sum(character(k,a)*hurwitz(s,a/period)
                            for a in range(1,period) if character(k,a))


def analytic(c,s,gain):
    if c == 1:
        z = 4*L(s,1)*L(s,-4)*(1+gain*4**(-s))
    elif c == 2:
        z = 2*2**(s/2)*L(s,1)*L(s,-8)
    elif c == 5:
        z = 5**(s/2)*(L(s,1)*L(s,-20) + L(s,-4)*L(s,5))
    else:
        raise ValueError(c)
    # Complex Stirling series after moving away from the origin.
    w = s + 32
    lg = (w-.5)*log(w)-w+.5*log(2*pi) - sum(log(s+k) for k in range(32))
    lg += sum(b/(2*j*(2*j-1)*w**(2*j-1)) for j,b in enumerate(BERNOULLI,1))
    return sqrt(cosh(pi*s.imag))*exp(lg - s*log(pi))*z


def check_integral(row,c,sigma,t,gain=D(0)):
    assert (D(row["c"]),D(row["sigma"]),D(row["t"])) == (c,sigma,t)
    assert 0 <= D(row["grid_error"]) < D("1e-20")
    x,y = midpoint(c,sigma,t,gain)
    assert abs(x-D(row["real"])) < D("1e-20")
    assert abs(y-D(row["imag"])) < D("1e-20")
    r = (x*x+y*y).sqrt()
    assert abs(r-D(row["magnitude"])) < D("1e-20")
    if c in (1,2,5):
        z = analytic(int(c),complex(float(sigma),float(t)),float(gain))
        assert abs(z-complex(float(x),float(y))) < 1e-8
    return r


def check_zeros(details):
    rows = read("zeros.csv")
    assert len(rows) == 200
    cases = {"center":(HALF,0), "below":(HALF,D("-.125")), "above":(HALF,D(".125")),
             "left":(D(".3"),0),"right":(D(".7"),0)}
    probes = {(int(r["index"]),D(r["c"]),r["probe"]):r for r in rows}
    heights = {}
    primary,controls = [],[]
    for k in range(1, 11):
        gamma = heights[k] = D(probes[k,D(1),"center"]["t"])
        assert heights.get(k-1, 0) < gamma < 50
        assert abs(L(complex(.5,float(gamma)),1)) < 1e-8
        for c,(name,(sigma,dt)) in product(SHAPES,cases.items()):
            r = probes[k,c,name]
            mag = check_integral(r,c,sigma,gamma+dt)
            if c in (1,2) and name=="center":
                primary.append(mag)
            else:
                controls.append(mag)
    if details:
        print("Largest inherited residual, smallest other probe",max(primary),min(controls))
    assert max(primary)<D("1e-18") and min(controls)>D("1e-8")
    return heights


def check_controls(heights,details):
    rows = read("controls.csv")
    assert len(rows)==154
    finite = {(r["kind"],int(r["index"]),int(r["c"]),r["cutoff"]):r for r in rows if r["index"]}
    sizes = []
    for k,gamma in heights.items():
        deletion = finite["delete_exact",k,1,""]
        assert tuple(map(D,(deletion[j] for j in ("sigma","t","gain","real","imag","magnitude")))) == (
            HALF,gamma,0,-4,0,4)
        assert deletion["grid_error"] == ""
        for c,n,kind in product((1,2),(20,80,160),("massive","finite")):
            row = finite[kind,k,c,str(n)]
            assert D(row["t"])==gamma and D(row["sigma"])==HALF
            assert D(row["gain"])==0 and row["grid_error"]==""
            s = complex(.5,float(gamma))
            z = 0j
            for a,b in product(range(-13,14),repeat=2):
                m = a*a+c*b*b
                if 0<m<=n:
                    energy = m/sqrt(c) if kind=="finite" else 2+m/65
                    z += energy**(-s)
            assert abs(z-complex(float(row["real"]),float(row["imag"]))) < 1e-8
            assert abs(abs(z)-float(row["magnitude"])) < 1e-8
            sizes.append(abs(z))
    artificial,others = [],[]
    gain_rows = {(r["kind"],D(r["sigma"]),D(r["gain"])):r for r in rows if not r["index"]}
    for kind,sigma,gain in product(("gain","gain_shift"),(D(".25"),HALF,D(".75")),
                                   (D(0),D(2).sqrt(),D(2),2*D(2).sqrt())):
        row = gain_rows[kind,sigma,gain]
        assert row["cutoff"]==""
        t = circle_constant()/D(4).ln() + (0 if kind=="gain" else D(".125"))
        assert abs(D(row["t"])-t)<D("1e-60")
        mag = check_integral(row,D(1),sigma,D(row["t"]),gain)
        if kind=="gain" and abs(gain-4**sigma)<D("1e-60"):
            artificial.append(mag)
        else:
            others.append(mag)
    if details:
        print("Smallest finite magnitude",min(sizes))
        print("Largest artificial residual, smallest gain control",max(artificial),min(others))
    assert len(artificial)==3 and max(artificial)<D("1e-18")
    assert min(others)>D("1e-8") and min(sizes)>1e-8


def check(details=False):
    with localcontext() as ctx:
        ctx.prec = 80
        check_counts()
        heights = check_zeros(details)
        check_controls(heights,details)
        print("105  Verified 160 shells, 200 spectral probes and 154 controls.")


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    check("--details" in sys.argv)
