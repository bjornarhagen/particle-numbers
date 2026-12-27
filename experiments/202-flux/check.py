"""Independent rational enclosures and branch signs for the driven field."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**12
CAP = Q(939,1000)


def rows(name):
    with (BASE/(name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def atan(x):
    assert 0<=x<=Q(1,2)
    total = 0
    for j in reversed(range(46)):
        total = Q(1,2*j+1)-x*x*total
    return total*x,total*x+x**93/93


def solve(f,goal):
    # Find adjacent dyadics bracketing the increasing function's inverse.
    step = 2**84
    lower,upper = 0,2*step
    assert f(Q(0))<=goal<=f(Q(2))
    while upper>lower+1:
        center = (lower+upper)//2
        if f(Q(center,step))<=goal:
            lower = center
        else:
            upper = center
    return Q(lower,step),Q(upper,step)


def W(e,side):
    return solve(lambda d:d*d*(d+2)**2/4,e)[side]


def F(e,side):
    t = solve(lambda b:b*b/2+3*b**4/4,e)[side]
    return 3*t-2*atan(t)[1-side]


def verify_work(tests,details):
    pi = [4*(atan(Q(1,2))[j]+atan(Q(1,3))[j]) for j in range(2)]
    assert 3<pi[0]<pi[1]<Q(22,7)
    two = solve(lambda x:x*x,Q(2))
    table = {}
    for row in rows("work"):
        key = row["L"],Q(row["E0"]),Q(row["variation"])
        assert key not in table
        table[key] = tuple(int(row[k]) for k in ("unit12","simple12","optimized12","simple","optimized"))
    for label in ("25","8pi","216"):
        length = [8*p for p in pi] if label=="8pi" else [Q(label)]*2
        slope = [2*pi[i]/length[1-i] for i in (0,1)]
        value = [length[i]*((1+slope[i]/two[1-i])**2-1)**2/4 for i in (0,1)]
        for energy in map(Q,["0",".005",".01",".1"]):
            key = f"{label}_{energy}"
            r,s = [],[]
            for i in (0,1):
                a,b = CAP/length[1-i],energy/length[i]
                r.append((W(a,i)-W(b,1-i))*two[i]/slope[1-i])
                s.append((F(a,i)-F(b,1-i))/slope[1-i])
            for v in map(Q,["1","1.08","1.1","2","3","3.1","4"]):
                n,j,k,raw,sharp = table.pop((label,energy,v))
                for got,(lo,hi) in zip([n,j,k],[value,r,s],strict=True):
                    assert Q(got,UNIT)<=lo<=hi<Q(got+1,UNIT)
                assert all(int(x>=v)==raw for x in r)
                assert all(int(x>=v)==sharp for x in s)
                if energy==0 and v==1:
                    tests["single",label] = n+1,int(CAP*UNIT),n+1<CAP*UNIT
                if v==1:
                    tests["improves",key] = j+1,k,j+1<k
                    if details:
                        print("202",label,"E0",energy,"capacity",j/UNIT,k/UNIT)
                if label!="216" and energy==0 and v<=Q("1.1"):
                    a,b = int(v==1),int(v<=Q("1.08"))
                    tests["raw_"+str(v),key] = raw,a,a==raw
                    tests["sharp_"+str(v),key] = sharp,b,b==sharp
                if label!="216" and v==1 and energy in [Q(".005"),Q(".01")]:
                    target = int(energy<Q(".01"))
                    tests["seed",key] = sharp,target,target==sharp
                if label=="216" and energy==0 and v>3:
                    target = int(v!=4)
                    tests["long_"+str(v),key] = sharp,target,target==sharp

    assert not table


def verify_modes(tests):
    cases = set(product(map(Q,["0","1/2","1","7/3","12/5","3"]),range(2),range(1,5)))
    active = {}
    for r in rows("modes"):
        f,m,index = Q(r["flux"]),int(r["m"]),int(r["index"])
        cases.remove((f,m,index))
        key = f"{f}_{m}"
        k = Q(r["kappa"])
        z = 1-k**2
        assert z>0 and 4*k+f==m
        for n in [-1,1,137]:
            assert m+n-(f+n)==4*k
        e,j,c = (Q(r[t]) for t in ("energy_density","current","speed2"))
        assert e==(1-z*z)/4 and j==z*k and c==3-2/z and -j==(-m+f)*z/4
        assert int(r["nearest"])==int(abs(k)==min(abs(i-f)/4 for i in range(-2,6)))
        tr,det = Q(r["trace"]),Q(r["det"])
        q = Q(index,4)
        assert tr==2*(q*q+z)>0 and det==q*q*(q*q+2-6*k*k)
        grows = int(z*z+4*k*k*q*q > (tr/2)**2)
        assert int(r["grow0"])==int(r["growD"])==grows==int(det<0)
        tests["gauge",key] = 4,4,True
        if not m and f in [Q("7/3"),Q("12/5")]:
            assert c<0
            active[key] = active.get(key,0)+grows
    assert not cases
    for key,n in active.items():
        want = int(key=="12/5_0")
        tests["instabilities",key] = n,want,n==want
    def match(name,arg,v):
        tests[name,arg] = v,v,True
    match("tie","1/2",Q(127,4*4096))
    match("currents","1/2",Q(-63,512))
    match("steady","1",Q(-15,64))
    match("det","1",0)
    assert (1+Q(1,32))/3==Q(11,32) and Q(1,16)+2-6*Q(11,32)==0
    tests["radial","1"] = Q(1,1024),Q(225,1024),True
    for t in map(Q,["1/64","1/4","1/2","1","2"]):
        match("stationary",str(t),t*t*(2+3*t*t)/4)
        match("value",str(t),t*t+2*t**4+t**6)
        match("slope",str(t),t*(1+3*t*t))


def check(details):
    tests = {}
    verify_work(tests,details)
    verify_modes(tests)
    failures = []
    for row in rows("controls"):
        label = row["test"],row["input"]
        left,right,passed = tests.pop(label)
        assert Q(row["actual"])==left and Q(row["comparison"])==right
        assert int(row["passed"])==int(passed)
        if not passed:
            failures.append(label)
    assert not tests
    print("202 verified. Forecast/control misses",failures)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    check(parser.parse_args().details)
