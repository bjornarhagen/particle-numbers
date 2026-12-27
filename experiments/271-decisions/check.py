"""271. Check by rotating the quadratic forms and combining score differences."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd,lcm,isqrt
from pathlib import Path


class Rad:
    def __init__(self,value,d=1):
        self.data = {d:Q(value)} if value else {}

    def __add__(self,y):
        if not isinstance(y,Rad):
            y = Rad(y)
        result = Rad(0)
        for d in self.data.keys() | y.data.keys():
            v = self.data.get(d,0)+y.data.get(d,0)
            if v:
                result.data[d] = v
        return result

    __radd__ = __add__

    def __mul__(self,y):
        if not isinstance(y,Rad):
            y = Rad(y)
        value = Rad(0)
        for a,u in self.data.items():
            for b,v in y.data.items():
                d = gcd(a,b)
                value += Rad(u*v*d,a*b//(d*d))
        return value

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self,y):
        return self+(-y)

    def pair(self,q):
        assert self.data.keys() <= {1,q}
        return self.data.get(1,Q(0)),self.data.get(q,Q(0)) if q!=1 else Q(0)

    def rational(self):
        return self.pair(1)[0]


def angular(label,e,axes,j):
    pole = j<0
    cos = Rad(1 if j<=0 else Q(-1,2))
    sin = Rad(0 if j<=0 else Q(3-2*j,2),3)
    h = Rad(1) if pole else Rad(Q(1,5),5) if axes==4 else Rad(Q(1,3),3)
    r = Rad(0) if pole else h*2 if axes==4 else Rad(Q(1,3),6)
    u,v,n = (h*cos,h*sin,-r),(-sin,cos,Rad(0)),(r*cos,r*sin,h)
    norm = 2+(2 if label==2 else 6)*e*e
    probs = {}

    def terms(x,y):
        real = x[0]*y[0]-x[1]*y[1]
        imag = x[0]*y[1]+x[1]*y[0] if label==2 else x[0]*y[0]+x[1]*y[1]-2*x[2]*y[2]
        return real,e*imag

    a,b = terms(n,n)
    probs[0] = Q(3,2)*(a*a+b*b)*(1/norm)
    part = tuple(Q(1,2)*(x-y) for x,y in zip(terms(u,u),terms(v,v)))
    for k,(a,b),(c,d) in [(2,part,terms(u,v)),(1,terms(u,n),terms(v,n))]:
        for t in [-1,1]:
            x,y = a+t*d,b-t*c
            probs[t*k] = (x*x+y*y)*(1/norm)
    assert sum(probs.values()).rational()==1
    if pole:
        q = 1
    elif axes == 4:
        q = 5 if label==2 else 15
    else:
        q = 3 if label==2 else 1
    scale = Q(15,4) if axes==7 or pole else Q(3,4)
    law = defaultdict(lambda:Rad(0))
    for m,p in probs.items():
        a,b = p.pair(q)
        assert a >= 0 and a*a>=q*b*b
        score = Q(5*m**3-m*(5 if axes==7 or pole else 17),8)/scale
        assert score.denominator==1
        law[int(score)] += p
    mean = sum(k*p*scale for k,p in law.items())
    variance = (sum(k*k*p*scale*scale for k,p in law.items())-mean*mean).rational()
    return {i:p.pair(q) for i,p in law.items()},q,mean,variance


def compound(law,q,repeats):
    def conv(x,y):
        out = defaultdict(lambda:(0,0))
        for k,(a,b) in x.items():
            for j,(c,d) in y.items():
                u,v = out[j+k]
                out[j+k] = u+a*c+q*b*d,v+a*d+b*c
        return out

    denom = lcm(*(z.denominator for value in law.values() for z in value))
    p = {j:(int(a*denom),int(b*denom)) for j,(a,b) in law.items() if a or b}
    total = {0:(1,0)}
    n = repeats
    while n:
        if n%2:
            total = conv(total,p)
        n //= 2
        if n:
            p = conv(p,p)
    return total,denom**repeats

def current(label,e,axes):
    p,_,pole,sigma = angular(label,e,axes,-1)
    group = [angular(label,e,axes,j) for j in range(3)]
    m,x,y = [v[2] for v in group]
    q = group[0][1]
    assert all(v[1]==q for v in group)
    factor = Rad(Q(5,6),5) if axes==4 else Rad(1,3)
    B = factor*(x+y-2*m)*Q(1,3)
    C = factor*(x-y)*Rad(Q(1,3),3)
    size = 2*e/(Q(4,15)+(Q(4,5) if label==0 else Q(4,15))*e*e)
    assert (pole.rational(),B.rational(),C.rational()) == (
        (0,0,size) if label==0 else (size,0,0))
    return p,[v[0] for v in group],q,size


def exact(label,e,axes,N):
    p,groups,q,_ = current(label,e,axes)
    pole,den = compound(p,1,N//2)
    tilted = []
    for g in groups:
        data,z = compound(g,q,N//6)
        tilted.append(data)
        den *= z
    pair = defaultdict(lambda:(0,0))
    for h,(a,b) in tilted[1].items():
        for j,(c,d) in tilted[2].items():
            index = h+j,3*(h-j)**2
            x,y = pair[index]
            pair[index] = x+a*c+q*b*d,y+a*d+b*c
    length = defaultdict(lambda:(0,0))
    for (j,r),(a,b) in pair.items():
        for k,(c,d) in tilted[0].items():
            v = (2*k-j)**2+r
            x,y = length[v]
            length[v] = x+a*c+q*b*d,y+a*d+b*c
    out = dict.fromkeys(["plus","minus","zero","tie"],0)
    s = 3 if axes==4 else 15
    g2 = Q(36,125) if axes==4 else Q(1,3)
    for w,(a,b) in length.items():
        assert b==0 and a>=0
        for z,(y,r) in pole.items():
            assert r==0
            sign = 225*z*z*g2-s*s*w
            tag = ("plus" if z>0 else "minus") if sign>0 else ("tie" if sign==0 else "zero")
            out[tag] += a*y
    assert sum(out.values())==den
    return {k:Q(v,den) for k,v in out.items()}

def rows(name):
    with (Path(__file__).parent/(name+".csv")).open(newline="") as file:
        records = list(csv.DictReader(file))
    out = {r["name"]:r for r in records}
    assert len(records)==len(out)
    return out


def check(details):
    bounds,tests = rows("bounds"),rows("controls")
    def same(k,lo,hi=None):
        z = bounds.pop(k)
        assert Q(z["lower"])==lo and Q(z["upper"])==(lo if hi is None else hi),k
    def test(k,m):
        z = tests.pop(k)
        assert Q(z["margin"])==m and int(z["passed"])==int(m>0),k
    def root(z,high=False):
        grid = 2**80
        k = isqrt(z.numerator*grid*grid//z.denominator)
        if high and k*k*z.denominator<z.numerator*grid**2:
            k+=1
        return Q(k,grid)

    var_z = 2*angular(0,Q(0),7,-1)[3]
    assert var_z==Q(225,8)
    centered = {}
    offset = {}
    for axes in [7,4]:
        prefix = f"d{axes}_"
        var = [angular(0,Q(0),axes,j)[3] for j in range(3)]
        assert var[1]==var[2]
        g2 = Q(36,125) if axes==4 else Q(1,3)
        vb = Q(8,3)*(var[0]+var[1]/2)/g2
        vc = 4*var[1]/g2
        same(prefix+"B",vb)
        same(prefix+"C",vc)
        low = 1-root(1/(1+var_z/max(vb,vc)),True)
        high = 1-root(1/(1+var_z/min(vb,vc)))
        centered[axes] = low,high
        same(prefix+"turn",low,high)
        offset[axes] = root(Q(225,65536)/vc,True)
        same(prefix+"shift",offset[axes])
    p = root(Q(225,65536)/var_z,True)
    gap = centered[4][0]-centered[7][1]
    same("pole_shift",p)
    same("center_gap",gap)
    test("limit_plus",gap/2-2*p-Q(1,20))
    test("limit_zero",gap-offset[7]-offset[4]-Q(3,25))

    flip = []
    ties = []
    for label in (2,0):
        target = "plus" if label else "zero"
        one,two = (4,7) if label else (7,4)
        for den in (4,64):
            prefix = f"f{label}_e{den}_"
            e = Q(1,den)
            margin = current(label,e,one)[-1]
            same(prefix+"margin",margin)
            test(prefix+"strict",margin)
            for n in (96,48,24,12):
                tag = prefix+str(n)
                outcomes = {k:exact(label,e,k,n) for k in (one,two)}
                for design,result in outcomes.items():
                    for key,value in result.items():
                        same(f"{tag}_d{design}_{key}",value)
                    ties.append(result["tie"])
                lead = outcomes[one][target]-outcomes[two][target]
                same(tag+"_gap",lead)
                if den ==64:
                    test(tag+"_lead",lead)
                    same(tag+"_ties_to_rival",lead-outcomes[two]["tie"])
                elif not label:
                    flip.append(-lead)
                if details:
                    print("271 compared",tag)
    test("tie",max(ties))
    test("reversal",max(flip))
    assert not bounds and not tests
    print("271 signed probabilities and limiting bounds verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    check(cli.parse_args().details)
