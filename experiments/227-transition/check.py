"""Independent checks of study 227, including even-mode normalization."""
import argparse
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1<<96


def read(name):
    path = HERE/(name+".csv")
    if name=="half" and not path.is_file():
        path = HERE.parent/"225-halforder"/"bounds.csv"
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def bracket(x):
    a,b = 0,2*GRID
    while b-a>1:
        j = (a+b)//2
        if Q(j*j,GRID**2)<=x:
            a = j
        else:
            b = j
    l,u = Q(a,GRID),Q(b,GRID)
    assert l*l<=x<u*u
    return l,u


def costs():
    controls = {}
    source = [r for r in read("half") if int(r["cutoff"])==64]
    lo, = [Q(r["lower"]) for r in source if r["item"]=="cost_low"]
    hi, = [Q(r["upper"]) for r in source if r["item"]=="cost_high"]
    assert hi>=lo>0
    prev = Q(0)
    for j,row in enumerate(read("costs")):
        f,p,q,x,y,a,b = (Q(row[key]) for key in
                         "ratio star_lo star_hi factor_lo factor_hi cost_lo cost_hi".split())
        assert j<=4 and 4*f==j
        assert row["status"]==("necessary" if j==4 else "limit")
        assert p*2*hi**2==q*2*lo**2==1
        controls["threshold"] = Q(29,200)<p<=q<Q(53,250)
        v,w = bracket(1-f)
        assert bracket(2/(1+w))[0]==x and bracket(2/(1+v))[1]==y
        assert a==lo*x and b==hi*y
        controls["factor_"+str(j)] = x>prev
        prev = y
    assert j==4
    # Maximize C² ≤ D t(1−t)/2 by differentiating in t=x².
    t = Q(1,2)
    assert 1-2*t==0
    peak = t*(1-t)
    controls["parabola"] = 2*peak==Q(1,2) and peak<2*peak
    controls["pair_vs_single"] = 2*peak<Q(3,4)<4*peak
    return controls


def coeff(j,d):
    # Return an integer bracket on GRID times the coefficient via the
    # fourth-power relation, with separate checks of both endpoints.
    target = (16**d)*GRID**4
    div = (16+j*j)**d
    t = isqrt(isqrt(target//div))
    assert div*t**4<=target<div*(t+1)**4
    return t


def kernels():
    table = read("kernels")
    assert len(table)==8
    controls = {}
    for i,r in enumerate(table):
        d = 2+i//4
        n = 8**(1+i%4)
        assert int(r["N"])==n and 4*Q(r["sigma"])==d
        terms = [coeff(j,d) for j in range(1,n+1)]
        even = GRID+2*sum(terms[1::2])
        odd = 2*sum(terms[::2])
        low = Q(even+odd,GRID)
        high = low+Q(2*n,GRID)
        anti = Q(even-odd-n,GRID),Q(even-odd+n,GRID)
        bounds = tuple(map(Q,(r[k] for k in "zero_lo zero_hi anti_lo anti_hi".split())))
        assert bounds==(low,high,*anti)
        x,y = Q(r["ratio_lo"]),Q(r["ratio_hi"])
        assert (high+anti[1])*x==2*low and (low+anti[0])*y==2*high
        # The average at antipodes kills odd modes. Even-mode dual mass
        # lies in [even,even+n]/GRID. The direct bound must contain its ratio.
        assert x<=1+Q(odd,even+n)<=1+Q(odd+n,even)<=y
        peaks = [Q(j**4 * 16**d,(16+j*j)**d) for j in range(n+1)]
        top = max(peaks)
        assert top==Q(r["peak_fourth"])
        cut = peaks.index(top)
        assert peaks[:cut]==sorted(peaks[:cut])
        assert peaks[cut:]==sorted(peaks[cut:],reverse=True)
        # Offline sum of absolute integer changes, with a grid allowance
        # at both ends of each difference.
        path = [0]+[j*v for j,v in enumerate(terms,1)]+[0]
        tv = sum(abs(u-v) for u,v in zip(path,path[1:]))
        assert tv+n*(n+1)<=8*GRID or top==4**4
        name = f"{d}_{n}"
        controls["variation_"+name] = top<=256
        controls["ratio_"+name] = x>Q(18,10) and y<Q(22,10)
        controls["off_"+name] = max(map(abs,anti))<1
        controls["stress_"+name] = high<=11 if n==8 and d==3 else low>11
    return controls


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    details = parser.parse_args().details
    tests = costs() | kernels()
    misses = [k for k,v in tests.items() if not v]
    count = len(tests)
    for row in read("controls"):
        assert int(row["passed"])==int(tests.pop(row["test"]))
    assert not tests
    if details:
        for row in read("costs"):
            print(row["ratio"],float(Q(row["cost_lo"])),float(Q(row["cost_hi"])),row["status"])
    print("227 verified",count,"comparisons. Misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
