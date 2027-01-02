"""One fractional-linear map fitted through labels 3, 5 and 8."""
import sys
from optical_prediction import select, synthetic, observed


def mapped(w,p):
    v = [i**(-p) for i in range(3,9)]
    t = [(a-v[0])/(v[-1]-v[0]) for a in v]
    r = (w[2]-w[0])/(w[-1]-w[0])
    k = t[2]*(1-r)/((1-t[2])*r)
    assert k>0
    return [w[0]+(w[-1]-w[0])*x/(x+k*(1-x)) for x in t]


def fit(name,w):
    for p in (1.8,2,2.2):
        a = mapped(w,p)
        e = [x/y-1 for x,y in zip(a,w)]
        assert max(abs(e[i]) for i in (0,2,5))<1e-12
        print(name,p,"errors percent at 4,6,7",*(f"{100*e[i]:+.6f}" for i in (1,3,4)))


if __name__=="__main__":
    if sys.argv[1:]==["--fits"]:
        name,xy = observed(sys.stdin.buffer.read(2000001))
        fit(name,select(xy))
    else:
        assert len(sys.argv)==1
        fit("synthetic",select(synthetic()))
