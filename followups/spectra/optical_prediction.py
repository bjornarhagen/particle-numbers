"""Anchor one trough and predict five. No network or saved observation files required by default."""
from bisect import bisect_left
from math import exp, isfinite, sqrt
from struct import iter_unpack
from hashlib import sha256
import sys


# Only these two exact public CALSPEC versions, with their published FITS layout.
SOURCES = {
    "7201cd8566d53d384430c3d5fd2ae8d8122e9a7f765711748b49336f63237672":
        ("Vega",9182),
    "1349da7b8b59ad035aefea8d7948f552b41b3897d07e5ad82ca162a53af97271":
        ("Sirius",8970),
}


def observed(data,infrared=False):
    if sha256(data).hexdigest() not in SOURCES:
        raise ValueError("Use one of the two documented FITS files, with the exact revision.")
    name,count = SOURCES[sha256(data).hexdigest()]
    assert data[5760:5768]==b"XTENSION" and data[8880:8888].strip()==b"END"
    rows = iter_unpack(">dffffhf",data[11520:11520+30*count])
    low,high = (9150,10200) if infrared else (3700,7000)
    xy = [(x,y) for x,y,_,_,_,good,_ in rows if low<=x<=high and good==1]
    assert len(xy)>(50 if infrared else 500) and all(0<y and isfinite(y) for x,y in xy)
    assert all(a[0]<b[0] for a,b in zip(xy,xy[1:]))
    return name,xy


def frequency(n,p=2):
    return 2**(-p)-n**(-p)


def synthetic(p=2):
    centers = [6500*frequency(3,p)/frequency(n,p) for n in range(3,9)]
    return [(x,(5000/x)**2*(1-sum(.35*exp(-((x-c)/13)**2) for c in centers)))
            for x in range(3700,7001)]


def select(xy,flank=.01,infrared=False):
    xs,ys = zip(*xy)
    def nearest(a):
        i = bisect_left(xs,a)
        assert 0<i<len(xs)
        return ys[i-1] if a-xs[i-1]<=xs[i]-a else ys[i]
    def pick(a,b,count):
        scores = []
        for x,y in xy:
            if a<=x<=b:
                sides = nearest(x*(1-flank))+nearest(x*(1+flank))
                scores.append((1-2*y/sides,x))
        chosen = []
        for score,x in sorted(scores,key=lambda t:(-t[0],t[1])):
            if all(abs(x-u)>=.008*u for u in chosen):
                chosen.append(x)
            if len(chosen)==count:
                return sorted(chosen,reverse=True)
        raise ValueError("Insufficient well-separated samples")
    if infrared:
        return pick(9350,10090,2)
    return pick(6300,6800,1)+pick(3810,5150,5)


def errors(w,p=2):
    return tuple(w[0]*frequency(3,p)/(x*frequency(n,p))-1 for n,x in enumerate(w[1:],4))


def rms(e):
    return sqrt(sum(u*u for u in e)/len(e))


def display(name,xy):
    w = select(xy)
    print(name,"usable samples",len(xy))
    print("selected wavelengths relative to red",*(f"{x/w[0]:.7f}" for x in w))
    for p in (1.8,2,2.2):
        e = errors(w,p)
        print("exponent",p,"rms percent",f"{100*rms(e):.6f}",
              "signed errors percent",*(f"{100*x:+.5f}" for x in e))
    print("all five within 0.25 percent",max(map(abs,errors(w)))<=.0025)


if __name__ == "__main__":
    if sys.argv[1:]==["--fits"]:
        display(*observed(sys.stdin.buffer.read(2000001)))
    elif len(sys.argv)==1:
        xy = synthetic()
        display("synthetic",xy)
        assert max(map(abs,errors(select(xy))))<.0025
    else:
        raise SystemExit("Use no options for synthetic checks or --fits with binary standard input")
