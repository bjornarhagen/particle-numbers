"""Study 270. Eliminate an amplitude and compare the circle radii."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path


def read(table):
    with (Path(__file__).resolve().parent/(table+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def location(x,r):
    """Compare x with sqrt(r)."""
    if x<0:
        return -1
    return int(x*x>r)-int(x*x<r)


def labels(turn,flat,node,positive):
    result = ("+" if positive else "-") if turn else ""
    if flat:
        result += "0"
    if node:
        result += "N"
    return result or "X"


def eliminate(p):
    a,u,z,v,b = p
    k = 6*z
    s = a+b
    d = a-b
    assert 2*d==v-u
    if not d:
        return labels(False,z>0,z<=6*a,False)
    if 4*b==k:
        a,b,u,v = b,a,v,u
    r = 4*a*b
    divisor = 4*b-k
    assert divisor
    def capacity(y):
        j = k*k+4*r-4*k*y
        h = 4*k*(s-y)
        return 4*u*u*j*h-(v*divisor**2-u*(j+h))**2
    # The capacity of a squared radius comparison is affine in y.
    t = capacity(0)
    slope = t-capacity(1)
    assert capacity(-1)==t+slope and slope>=0
    if not slope:
        valid = t>=0
    else:
        valid = location(Q(-t,slope),r)<=0
    if not valid:
        return "X"
    if not z:
        return labels(True,False,False,d>0)
    nodal = s-Q(3*d*d,2*z)
    right,left = location(nodal,r),location(-nodal,r)
    turn = right<0 and (not slope or capacity(nodal)>0)
    flat = left<0
    node = right<=0 and left<=0 and capacity(nodal)>=0
    return labels(turn,flat,node,d>0)


def identity(p):
    a,u,z,v,b = p
    return (sum(p)-4*z)*(2*(u+v)-a-b+3*z)-9*(a-b)**2


def grid_cases(tests):
    total = 48
    counts = Counter()
    for u in range(total+1):
        for v in range(total+1-u):
            if (u-v)%2:
                continue
            d = (v-u)//2
            for b in range(total-u-v+1):
                a = d+b
                z = total-u-v-a-b
                if min(a,z)<0:
                    continue
                p = a,u,z,v,b
                outcome = eliminate(p)
                assert tests.pop(p)==outcome
                assert eliminate(p[::-1])==outcome.replace("+","*").replace("-","+").replace("*","-")
                if not d:
                    continue
                if 2*b==3*z:
                    counts["swap"] += 1
                if min(p):
                    names = "reject" if outcome=="X" else (
                        "both" if "0" in outcome and outcome[0] in "+-" else
                        "turn" if outcome[0] in "+-" else "none" if "0" in outcome else "node")
                    counts[names] += 1
                    if outcome!="X":
                        turn = identity(p)>0 and location(Q(2*z,3)-a-b,4*a*b)<0
                        flat = location(a+b-Q(2*z,3),4*a*b)<0
                        assert turn==(outcome[0] in "+-") and flat==("0" in outcome)
                if outcome!="X" and u+v+4*(a+b)==2*total:
                    allowed = 9*d*d<total*min(4*z,total-4*z)
                    assert allowed==(outcome[0] in "+-" and "0" in outcome)
    return counts


def challenge(counts,data):
    def match(name,val,want):
        rec = data.pop(name)
        assert rec["value"]==str(val) and rec["expected"]==want
        ok = val>0 if want=="positive" else val==want
        assert int(rec["passed"])==int(ok)
    for name in ("reject","turn","none","both","swap"):
        match(name,counts[name],"positive")
    for i,raw in enumerate(((1,0,0,2,0),(6,0,2,6,3),(25,0,6,32,9))):
        a,u,z,v,b = raw
        assert identity(raw)==0 and u==0 and 6*z*v==4*b*v
        if i:
            # At gamma=0 the center displacement is along the long axis.
            # At gamma=pi/2 it is along the short one.
            assert location(Q(2*z,3)-a-b,4*a*b)<0
            assert location(a+b-Q(2*z,3),4*a*b)==(-1 if i==1 else 0)
        for j,p in enumerate((raw,raw[::-1])):
            expected = ("-" if j else "+")+("","0N","N")[i]
            match(f"miss{i}_{j}",eliminate(p),expected)
    for i,(p,d) in enumerate(((Q(9,80),Q(133,6480)),(Q(1,8),Q(1,18)),
                                (Q(1,8),Q(1,36)),(Q(32,121),Q(27,1331)))):
        s = (1+p)/3
        t = 1-p-s
        q = 2*p/3
        r = s*s-d
        assert r>0 and t*t>4*d and s>q
        phi = 9*(t*t-4*d)-(t-2*s+6*p)**2
        zero = location(s-q,r)
        for j in (-1,1):
            val = labels(phi>0,zero<0,phi>=0 and zero<=0,j>0)
            want = ("+0N","N","+0N","0")[i]
            match(f"cyclic{i}_{j}",val,want if j>0 else want.replace("+","-"))


def main(details):
    tests = read("tests")
    cases = {tuple(int(t[k]) for k in ("p2","p1","p0","m1","m2")):t["result"]
             for t in tests}
    assert len(tests)==len(cases)
    counts = grid_cases(cases)
    assert not cases
    controls = read("controls")
    data = {r["test"]:r for r in controls}
    assert len(controls)==len(data)
    challenge(counts,data)
    assert not data
    if details:
        print("270 checked",len(tests),"lists",len(controls),"controls")
        print("      counts",dict(sorted(Counter(r["result"] for r in tests).items())))
        print("      misses",[r["test"] for r in controls if r["passed"]!="1"])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
