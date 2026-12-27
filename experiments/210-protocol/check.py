"""Independent checks of speed and pulse schedules."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
from pathlib import Path
import argparse
import csv


ROOT = Path(__file__).resolve().parent
S = 10**10
E = Q(939,1000)


def read(name):
    with (ROOT/(name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def root(x,j):
    q = isqrt(int(x*2**180))
    assert q*q<=x*2**180<(q+1)**2
    return Q(q+j,2**90)


def scales(w):
    def atan(z,i):
        a = 0
        for k in reversed(range(42)):
            a = Q(1,2*k+1)-z*z*a
        return z*a+i*z**85/85
    pi = [4*(atan(Q(1,2),i)+atan(Q(1,3),i)) for i in [0,1]]
    C2 = [p/4 if w==1 else p*p/108 for p in pi]
    length = [8*p for p in pi] if w==1 else [Q(216)]*2
    def moment(n):
        x = 1
        for k in range(1,n+1):
            x *= Q(2*k,2*k+1)
        return x
    V2 = [w*(moment(6)-w*moment(3)**2/l) for l in length]
    return C2,V2


def ceilings(test):
    keys = set(product([1,10],map(Q,[0,"1/4","1/2","3/4",1,2,3,4]),(1,2,6)))
    for row in read("ceilings"):
        w,F,n = int(row["w"]),Q(row["F"]),int(row["pulses"])
        keys.remove((w,F,n))
        D = min(abs(F-z) for z in range(-1,6))
        C2,B2 = scales(w)
        names = ["drive10","floor10","old10","sync10","fixed10","ratio10"]
        for i in (0,1):
            j = 1-i
            C = root(C2[i],i)
            A2,K0 = F*F*C2[i],D*D*C2[i]
            assert int(row["drive10"])==int(C*F*S)
            assert int(row["floor10"])==int(K0*S)
            assert int(row["covered"])==int(A2<=E)
            if A2>E:
                assert all(row[key]=="" for key in names[2:])
                continue
            margin = E-F*F*C2[j]
            factor = n*root(B2[j],j)
            old = margin/((root(E,j)+F*root(C2[j],j))*factor)
            sync = root(margin,i)/factor
            denom = root(E-K0,j)+root((F*F-D*D)*C2[j],j)
            fixed = margin/(factor*denom)
            ratio = (root(E,i)+F*C)/root(E-A2,j) if F else Q(1)
            for key,value in zip(names[2:],(old,sync,fixed,ratio),strict=True):
                assert int(row[key])==int(value*S)
        if int(row["covered"]):
            old,sync,fixed,ratio = [int(row[k]) for k in names[2:]]
            assert old<=fixed<=sync
            assert (old==fixed)==(D==0) and (fixed==sync)==(F<=Q(1,2))
            if w==1 and F==1:
                test("ratio"+str(n),2*ratio>9*S)
                if n==1:
                    test("pass67",100*sync>67*S)
                    test("miss69",100*sync<69*S)
            if w==1 and n==1 and F in [Q(1,2),Q(3,4)]:
                peak = Q(11,10) if F==Q(1,2) else Q(27,50)
                test("floor"+str(F),old<S*peak<fixed)
    assert not keys


def schedules(check,detail):
    runs = [(1,Q(1,10),1),(1,Q(3,20),1),(1,Q(1,2),1),(10,Q(3,100),3)]
    data = {}
    for r in read("schedules"):
        key = (int(r["w"]),Q(r["h"]),int(r["F"])),int(r["pulses"]),Q(r["fraction"])
        assert key not in data
        data[key] = r
    for run in runs:
        w,h,f = run
        speed,height = scales(w)
        for n in range(1,9):
            values,gains = [],[]
            for k in range(9):
                r = Q(k,8)
                row = data.pop((run,n,r))
                for i in (0,1):
                    X = speed[i]*f*f
                    Y = height[i]*(n*h)**2
                    length = 0
                    for amount in [r,1-r]:
                        squared = X*amount**2+Y/4
                        # The falling leg can never cost less than its vertical drop.
                        assert squared>=Y/4
                        assert 3**2*(squared/9)==squared and squared+0==squared
                        length += root(squared,i)
                    a = root(X,i)+root(Y,i)
                    assert int(row["separate10"])==int(a*S)
                    assert int(row["old_passed"])==int(a*a<=E)
                    assert int(row["length10"])==int(length*S)
                    assert int(row["passed"])==int(length**2<=E)
                    if k==4:
                        assert int(root(X+Y,i)*S)==int(length*S)
                values.append(int(row["length10"]))
                gains.append(int(row["passed"]))
            assert values==values[::-1] and values.index(min(values))==4
            if detail:
                print("210",run,"pulses",n,"passes at",sum(gains),"of 9 fractions")
            if run in (runs[0],runs[-1]):
                check(f"limit{w}_{n}",gains[4],n<7)
            if n==1 and run==runs[1]:
                check("rise",gains[-1])
            if n==1 and run==runs[2]:
                check("interior",gains[0]==gains[8]==0 and gains[4]==1)
    assert not data


def run(detail):
    expected = {}
    def check(name,value,target=1):
        assert name not in expected
        expected[name] = int(value),int(target),int(value==target)
    ceilings(check)
    schedules(check,detail)
    for w in [1,10]:
        C,B = scales(w)
        check("empty"+str(w),16*C[0]<=E,0)
        for f in (Q(1,2),Q(3,4)):
            energies = [(m-f)**2 for m in range(-2,3)]
            check(f"tie_{w}_{f}",energies.count(min(energies)),2 if f<Q(3,4) else 1)
        check("reverse"+str(w),root(C[0]+B[0],0)+root(C[0],0)/2>root(C[1]+B[1],1))
    misses = []
    for row in read("controls"):
        key = row["test"]
        v = tuple(int(row[k]) for k in ("actual","target","passed"))
        assert v==expected.pop(key)
        if not v[-1]:
            misses.append(key)
    assert not expected
    print("210 verified. Forecast misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    run(parser.parse_args().details)
