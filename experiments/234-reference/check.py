"""234. Check the thresholds, then propagate and unwrap independently."""
from cmath import rect
import csv
from fractions import Fraction as Q
from itertools import product
from math import atan2, cos, pi, sin, sqrt, tau
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
MODES = {"A":[6,3,2,1],"B":[2,1,6,3]}
W = {"plane":3,"ripple":-2,"A":-3,"B":1}


def limits(label):
    if label not in MODES:
        m = W[label]
        return Q(1),Q(1),Q(m*m+(8 if m==-2 else 0))
    v = MODES[label]
    # Fourier weights of the normalized density, starting at zero.
    d = [sum(a*b for a,b in zip(v,v[k:])) for k in range(4)]
    assert d==[50,26,15,6]
    # 50 I - 16 = 4 (x+1)(12x²+3x+1), x=cos 2θ.
    assert [d[0]-2*d[2]-16,2*d[1]-6*d[3],4*d[2],8*d[3]]==[4,16,60,48]
    assert 3**2<4*12
    energy = sum((c*(2*j-3))**2 for j,c in enumerate(v))
    return Q(16,50),Q(sum(v)**2,50),Q(energy,50)


def margins():
    for name in W:
        low,high,energy = limits(name)
        m = 0
        while low*(m+1)**2<=energy:
            m += 1
        p = 2*m+1
        for kind in ("point","bin"):
            point = kind=="point"
            l = 2
            # Require sqrt(2) chi <= pi/2 or chi <= pi/8 respectively.
            def enough(count):
                ratio = 4*energy/(low*p*count)
                return 2*ratio<=Q(1,4) if point else ratio<=Q(1,64)
            while not enough(l):
                l += 1
            assert not enough(l-1)
            lam = Q(1,2) if point else low/high/16
            budget = low/4 if point else low/8-lam*high
            eps = budget*3/(2*p)
            n = p*l
            width = lam/n
            peak = Q(1,3)*Q(3,2)/width
            # Simpson with a midpoint correction for the quartic,
            # equivalently Boole's exact five-point rule.
            squares = [(2*x*(1-x))**2 for x in [Q(j,4) for j in range(5)]]
            integral = sum(w*x for w,x in zip([7,32,12,32,7],squares))/90
            extra = 2*integral/width
            assert low*extra>energy
            yield name,kind,low,high,energy,p,l,n,eps,lam,peak,low*extra,high*extra


def bounds():
    # sin(pi/8)^2=(1-1/sqrt(2))/2. Bound the radical by 7/10 and 71/100.
    assert Q(7,10)**2<Q(1,2)<Q(71,100)**2
    assert Q(1,16)<(1-Q(71,100))/2
    assert Q(9,16)<(1+Q(7,10))/2<(1+Q(71,100))/2<Q(17,18)**2
    lengths = [Q((2*x-y-z)**2+3*(y-z)**2,36)
               for x,y,z in product([1,-1],repeat=3)]
    assert max(lengths)==Q(4,9)
    for i in range(65):
        x = i/64
        u = pi*x*x*(1-2*x/3)
        a,b = 4*sin(u)**2/3,4*sin(u)*cos(u)/sqrt(3)
        assert -1e-12<=a<=b+1e-12 and a+b<=2+1e-12
        z = complex(2,-3)
        y = [abs(z*rect(1,q)+1)**2 for q in (0,2*u,-2*u)]
        c = complex((2*y[0]-y[1]-y[2])/6,(y[2]-y[1])/sqrt(12))
        assert abs(c-complex(2*a,-3*b))<1e-12
        assert abs(1-(a+b)/2)+abs((b-a)/2)<=1+1e-12


def value(label,t):
    if label=="plane":
        return rect(1,3*t)
    if label=="ripple":
        return rect(1,4*sin(t))/rect(1,2*t)
    return sum(rect(c,(2*j-3)*t) for j,c in enumerate(MODES[label]))/sqrt(50)


def angle(z):
    return atan2(z.imag,z.real)


def trial(label,kind,p,l,eps,lam):
    n = l*p
    freq = range(p)
    roots = [[rect(1,tau*r*j/p) for j in freq] for r in freq]
    shifts = [rect(1,pi*r-pi*r*r/p) for r in freq]
    links = [0]*n
    errors = []
    for r in range(l):
        center = tau*(r+0.5)/n
        if kind=="point":
            samples = [(center,1,1)]
        elif r in (0,l-1):
            edge = pi*lam/n
            samples = [(center,1-lam,1),(edge if r==0 else tau/p-edge,lam,0.5)]
        else:
            samples = [(center+pi*s/(2*n),0.5,1) for s in (-1,1)]
        signals = [0]*p
        for arm,sign in enumerate((0,1,-1)):
            readings = [eps if (j*(r+1+arm)+r+1+3*arm)%7<=2 else -eps for j in freq]
            for x,mass,s in samples:
                f = [value(label,x+tau*k/p) for k in freq]
                f[0] *= rect(1,sign*tau*s/3)
                # Fourier analysis of the inputs, free phase, then synthesis.
                v = [sum(z*w.conjugate() for z,w in zip(f,row))*phase/p
                     for row,phase in zip(roots,shifts)]
                for j,row in enumerate(roots):
                    readings[j] += mass*abs(sum(z*w for z,w in zip(v,row)))**2
            for j,density in enumerate(readings):
                signals[j] += density*(1/3 if not sign else complex(-1,-sign*sqrt(3))/6)
        v = [1]
        for k in range(1,p):
            z = shifts[k]*sum(c.conjugate()*w for c,w in zip(signals,roots[k]))
            exact = value(label,center+tau*k/p)/value(label,center)
            errors.append(abs(angle(z/exact)))
            v.append(z)
        for k in freq:
            links[k*l+r] = v[(k+1)%p]*v[k].conjugate()
    raw = round(sum(angle(v) for v in links[::l])/tau)
    lifted = [angle(links[0])]
    for a,b in zip(links,links[1:]):
        lifted.append(lifted[-1]+angle(b/a))
    turns = [sum(lifted[r::l])/tau for r in range(l)]
    assert all(abs(t-round(t))<1e-8 and (round(t)-W[label])%p==0 for t in turns)
    assert max(errors)<(pi/8 if kind=="point" else 3*pi/16)
    if label=="ripple":
        assert raw!=W[label]
    return f"{max(errors):.6f}",raw,W[label],1


def controls():
    bounds()
    for label,kind,_,_,energy,p,l,n,eps,lam,*_ in margins():
        result = trial(label,kind,p,l,float(eps),float(lam))
        yield (label,kind,p,n,energy,W[label],"",*result)
    for p in range(2,17):
        limit = (p+1)//2
        assert len({i%p for i in range(1-limit,limit)})==2*limit-1
        a = limit-p
        assert limit%p==a%p and abs(a)<=limit
        # Translations on each input orbit multiply every entry by
        # one common phase exp(i P x).
        assert all((limit*j-a*j)%p==0 for j in range(p))
        assert (limit**2-a*a)% (2*p)==p*(p%2)
        yield "clock","",p,"",limit**2,a,limit,"","","",1
    # The phase difference is exactly one turn throughout the long
    # return, and zero at the beginning of the first gap.
    k = Q(3,10)/(Q(1,32)*Q(31,32))
    assert k<16 and (Q(1,2)+Q(1,2),Q(-1,2)+Q(1,2))==(1,0)
    yield "sparse","point",8,32,k,1,0,"","","",1


def verify(name,cols,rows):
    count = 0
    with (HERE/(name+".csv")).open() as stream:
        reader = csv.reader(stream)
        assert next(reader)==cols.split()
        for row,target in zip(reader,rows,strict=True):
            assert row==list(map(str,target)),(name,row,target)
            count += 1
    return count


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    a = verify("margins","state camera rho B kappa P L N epsilon taper slope lower upper",margins())
    b = verify("controls","state camera P N kappa W other max_angle raw recovered pass",controls())
    if "--details" in sys.argv:
        print(f"{a} camera designs, {b} controls including 16 indistinguishable pairs")
    print("234 verified")
