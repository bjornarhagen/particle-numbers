"""Independently bound projections of a reported ring experiment."""
import argparse
import csv
from fractions import Fraction as R
from pathlib import Path
from itertools import product


HERE = Path(__file__).resolve().parent
UNIT = 10**9
GRID = 2**90


def read(name):
    with (HERE/(name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_input():
    rows = read("inputs")
    expected = {
        "R":R(192,10),"dR":R(3,10),"r":R(105,10),"dr":R(8,10),
        "z":600,"dz":5,"nu":2000,"spot":8,"maximum":3,
        "rise":R(1,2),"hold":R(1,2),"fall":R(1,2),
        "low":R(50,100),"high":R(57,100),"effective":R(126,100),
        "factor":R(106,100),"beta_low":2,"beta_high":1,
    }
    assert len(rows)==len(expected)
    for row in rows:
        name = row["name"]
        assert expected.pop(name)==R(row["value"])
        page = 3 if name in ("low","high") else 4 if name in (
            "effective","factor","beta_low","beta_high") else 2
        assert int(row["page"])==page
        unit = ("um" if name in ("R","dR","r","dr","spot") else
                "s" if name in ("rise","hold","fall") else
                "mu0" if page==3 else "ratio" if page==4 and name!="effective" else "Hz")
        assert row["unit"]==unit
    assert not expected


def inverse(power,x):
    lo,hi = 0,GRID*10000
    assert x>=0 and R(hi,GRID)**power>x
    while hi-lo>1:
        md = (lo+hi)//2
        if md**power*x.denominator<=GRID**power*x.numerator:
            lo = md
        else:
            hi = md
    return R(lo,GRID),R(hi,GRID)


def pi_bounds():
    def angle(x):
        v = 0
        for k in reversed(range(42)):
            v = R(1,2*k+1)-x*x*v
        return x*v,x*v+x**85/85
    return [4*(angle(R(1,2))[j]+angle(R(1,3))[j]) for j in (0,1)]


def root(x):
    return inverse(2,x)


def scale(label,tag):
    nu = 1000 if label=="nu1000" else 3000 if label=="nu3000" else 2000
    spot = 4 if label=="spot4" else 8
    fq = R(63,50 if label=="corrected" else 53)
    height = R(1,2) if tag=="low" else R(57,100)
    p = pi_bounds()
    ratio = R(spot*5,96)
    mult = inverse(3,R(1,2))
    widen = [root(1/(1-mult[i]))[i] for i in (0,1)]
    x = root(2*nu/fq)
    w = [ratio*widen[i]*x[i] for i in (0,1)]
    assert w[1]<p[0]*x[0] and 2*p[0]*x[0]>25
    amp,lower = [],[]
    values = []
    for i in (0,1):
        length = 2*p[i]*x[i]
        inverse_fraction = ratio*widen[1-i]/(2*p[i])
        amp.append(root(w[i]*(R(1024,3003)-R(256,1225)*inverse_fraction))[i])
        lower.append(R(49,100)*root(x[i]*ratio/(1+ratio/p[i]))[i])
        values.append([x[i],R(96,5)/x[1-i],length,x[i]*ratio,w[i],
                       root(nu*fq)[i],root(nu*fq+(fq/2)**2)[i]])
    return (nu,spot,fq,height),values,p,amp,lower


def verify(details):
    check_input()
    tests = {}
    def record(key,v,w=1):
        assert key not in tests
        tests[key] = int(v),w,int(v==w)
    record("vertical",2000>605*3)
    record("width",R(97,195)>R(49,100))
    record("duration",3*R(1,2)==R(3,2))
    cases = ("nominal","corrected","nu1000","nu3000","spot4")
    table = {}
    for r in read("projection"):
        key = r["case"],r["height"],r["probe"]
        assert key not in table
        table[key] = r
    keys = "X9 ell9 L9 d9 w9 sound9 onset9 f9 phi9 drive9 B9 lower9 allowed9".split()
    cap = root(R(939,1000))
    for label,tag in product(cases,["low","high"]):
        src,rows,pi,amp,half = scale(label,tag)
        _,_,fq,h = src
        fit = [R(63,50)*(R(1,4)+(2 if tag=="low" else 1)/(2*p)) for p in pi[::-1]]
        if label=="nominal":
            if tag=="low":
                record("sound",45<rows[0][5]<rows[1][5]<rows[0][6])
                record("subsonic",3*100<7*rows[0][5])
            record("shape_"+tag,h*half[0]>cap[1])
            record("fit_"+tag,fit[1]<1)
        for probe,frequency in [("zero",0),("fit",None),("quantum",R(63,50)),("two",2),("top",3)]:
            r = table.pop((label,tag,probe))
            assert tuple(R(r[k]) for k in ["nu","spot","fq","A"])==src
            for i in (0,1):
                f = fit[i] if frequency is None else R(frequency)
                phi = f/fq
                drive = phi*root(pi[i]/rows[1-i][0])[i]
                fields = rows[i]+[f,phi,drive,h*amp[i],h*half[i]]
                for key,x in zip(keys[:-1],fields,strict=True):
                    assert int(r[key])==int(x*UNIT)
                assert int(r["bare"])==int(drive<cap[1-i])
                assert int(r["compact"])==int(h*amp[i]+drive<cap[1-i])
                assert int(r["blocked"])==int(h*half[i]+drive>cap[1-i])
                other_f = fit[1-i] if frequency is None else R(frequency)
                other_drive = other_f/fq*root(pi[1-i]/rows[i][0])[1-i]
                limit = max(0,(cap[i]-other_drive)/amp[1-i])
                assert int(r["allowed9"])==int(limit*UNIT)
                if label=="nominal" and probe=="top" and tag=="low":
                    if not i:
                        record("weak",limit>R(1,20))
                        record("middle",limit>R(1,10),0)
                    else:
                        assert (limit>R(1,20))==tests["weak"][0]
                        assert (limit>R(1,10))==tests["middle"][0]
            key = "_".join((label,tag,probe))
            record("bare_"+key,int(r["bare"]))
            record("compact_"+key,int(r["compact"]),0)
            if details and probe in ("fit","top"):
                print(key,"B9",r["B9"],"ceiling9",r["allowed9"],"blocked",r["blocked"])
    assert not table
    misses = []
    for row in read("controls"):
        key = row["test"]
        assert tuple(int(row[k]) for k in ["actual","expected","passed"])==tests.pop(key)
        if not int(row["passed"]):
            misses.append(key)
    assert not tests
    print("207 verified. Comparison misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    verify(parser.parse_args().details)
