"""Independently re-evaluate the incoming ray, trajectory enclosure and cap."""
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LO = Q(48707084490,10**10)
HI = Q(48707084492,10**10)
S = 1<<80
P = 1<<48


def get(name,source=None):
    file = HERE/(name+".csv")
    if source and not file.is_file():
        file = HERE.parent/source/file.name
    with file.open(newline="") as f:
        return list(csv.DictReader(f))


def exp_sum(x):
    lo = term = Q(1)
    for i in range(1,21):
        term *= x/i
        lo += term
    return lo,lo+term*x*22/(21*(22-x))


def constants(details):
    nodes = {r["test"]:r for r in get("nodes","183-slips")}
    assert nodes["start_min"]["passed"]==nodes["end_max"]["passed"]=="1"
    assert Q(nodes["start_min"]["lower"])>0>Q(nodes["end_max"]["upper"])
    def span(label):
        row = nodes[label]
        assert int(row["passed"])
        return Q(row["lower"]),Q(row["upper"])
    v,w = span("velocity")
    a,b = span("slope")
    assert v<w<Q(-377,1000) and Q(12,100)<a<b<Q(121,1000)
    damping_low = 1/exp_sum(HI/4)[1]
    damping_high = 1/exp_sum(LO/4)[0]
    assert Q(295,1000)<damping_low<damping_high<Q(297,1000)
    limit = a/damping_high,b/damping_low
    expected = {"s":(a,b),"real_time":(v,w),"d":(damping_low,damping_high),
                "cap":limit,"coarse":(Q(120,297),Q(121,295))}
    assert Q(120,297)<Q(405,1000)<Q(407,1000)<Q(121,295)
    assert LO>Q(77,16) and HI<Q(78,16)
    assert HI-LO==Q(2,10**10)
    assert HI/4<Q(5,4)
    e = Q(1,2**40)
    expected["series"] = Q(5,4)**17/factorial(17)+Q(1,2**47),e
    for i in range(128):
        assert 2*i*e*(1+e)+e+Q(1,2**47)<2*(i+1)*e
    expected["power"] = e+Q(1,2**47)+254*e*e,2*e
    expected["final"] = 256*e,Q(1,2**32)
    for row in get("constants"):
        key = row["item"]
        x,y = expected.pop(key)
        assert x==Q(row["lower"]) and y==Q(row["upper"]) and x<=y
        if key in ("series","power"):
            assert x<y
    assert not expected
    if details:
        print("cap",*(float(x) for x in limit),"inside forecast",
              Q(405,1000)<limit[0]<=limit[1]<Q(407,1000))


def angles(theta):
    # One integer quotient per component of the Taylor sum.
    n,d = theta.numerator,theta.denominator
    assert 0<=4*n<=5*d
    common = factorial(16)*d**16
    a = b = 0
    x,y = 1,0
    for i in range(17):
        factor = common//(factorial(i)*d**i)
        a,b = a+factor*x,b+factor*y
        x,y = -y*n,x*n
    c,s = P*a//common,P*b//common
    rights = [(P,0)]
    for _ in range(128):
        u,v = rights[-1]
        rights.append(((u*c-v*s)>>48,(u*s+v*c)>>48))
    return [(u,-v) for u,v in rights[:0:-1]]+rights


def verify_row(values,m,k,data,base):
    assert k==int(data["index"]) and m==int(data["slabs"])
    i = int(data["step"])-1
    local = Q(2*k+1,2*m)
    time = (i+local)/16
    assert time==Q(data["center"])
    angles0 = angles((LO-time)/4)
    tx,ty = 0,0
    for j in range(17):
        factor = (2*k+1)**j*(2*m)**(16-j)
        block = values[257*j:257*(j+1)]
        tx += factor*sum(a*w[0] for a,w in zip(block,angles0,strict=True))
        ty += factor*sum(a*w[1] for a,w in zip(block,angles0,strict=True))
    unit = (2*m)**16*P*(1<<40)
    x,y = tx//unit,ty//unit
    assert x==int(data["real40"]) and y==int(data["imag40"])
    assert base==Q(data["error"])
    def lower(v):
        a = abs(Q(v,1<<40))-base
        return a*a if a>0 else Q(0)
    return lower(x),lower(y)


def verify(details):
    csv.field_size_limit(2**20)
    settings = [r for r in get("attempts","156-persist")
                if r["id"]=="2" and r["input"] in ("32","exact")]
    assert {r["input"] for r in settings}=={"32","exact"}
    for row in settings:
        assert all(int(row[k])==v for k,v in zip(("degree","K","bits","rate","step"),
                                                  (16,128,80,16,208),strict=True))
        assert row["status"]=="permanent"
    constants(details)
    source = [r for r in get("steps","156-persist") if r["id"]=="2"]
    assert len(source)==208
    data = iter(get("ray"))
    tests = iter(get("controls"))
    for m in (1,8):
        xx,yy = Q(0),Q(0)
        for i,row in enumerate(source[:77],1):
            assert int(row["step"])==i
            coeff = list(map(int,row["coefficients"].split()))
            assert len(coeff)==17*257
            c,t,x = 0,0,0
            for ix,v in enumerate(coeff):
                j,l = divmod(ix,257)
                c += abs(v)
                t += abs(v)*j
                x += abs(v)*abs(l-128)
            half = Q(1,2*m)
            phase_error = ((HI-LO)+half/16)/4
            error = Q(13,10**14)+Q(1,2**40)+(c*Q(1,2**32)+t*half+x*phase_error)/S
            for j in range(m):
                r = next(data)
                assert int(r["step"])==i
                a,b = verify_row(coeff,m,j,r,error)
                xx += a/(m*16)
                yy += b/(m*16)
            if i%16==0 or i==77:
                for k in (1,3):
                    test = next(tests)
                    assert (m,i,k)==tuple(int(test[name]) for name in ("slabs","steps","weight"))
                    upper = HI*(1+Q(1,16))-(xx+k*yy)
                    assert (xx,yy,upper)==tuple(Q(test[name]) for name in ("real_bound","imag_bound","upper"))
                    assert int(test["negative"])==(upper<0)
                    if details:
                        print("slabs",m,"through",i,"weight",k,"upper",float(upper))
    assert next(data,None) is None and next(tests,None) is None
    print("Verified 693 incoming ray enclosures and 20 comparisons")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--details" in sys.argv)
