"""Recompute Fourier moments by polynomial Horner evaluation and check all budgets."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 1<<96
TRACE = 1<<80
PH = 1<<112
M = 1<<72
FREQ = 65
ERR = Q(3,10**11)
J = lcm(*range(1,54))


def read(name):
    f = HERE/(name+".csv")
    if not f.exists():
        if name=="slopes":
            f = HERE.parent/"199-imaginary"/"slopes.csv"
        else:
            f = HERE.parent/"221-adjoint"/("traces.csv" if name=="traces" else "bounds.csv")
    with f.open(newline="") as stream:
        return list(csv.DictReader(stream))


def floor(x,d=W):
    return Q((x*d)//1,d)


def above(x):
    return -floor(-x)


def sqrt(x,j=1):
    assert x>=0
    a = isqrt(int(x*W*W))
    assert a*a<=W*W*x<(a+1)**2
    return Q(a+j,W)


def verify_angles():
    base = Q(5,4)**33/factorial(33)+Q(2,PH)
    assert base<Q(1,2**110)
    change = Q()
    for _ in range(64):
        change += (1+change)*base+Q(2,PH)
    rest = Q(2**37,factorial(37))
    assert change<Q(1,2**100) and change*(1+rest)+rest<Q(1,W)


def powers(left):
    re,im = Q(1),Q(0)
    for j in range(32,0,-1):
        a = left/(4*j)
        re,im = 1-im*a,re*a
    x,y = (PH*re)//1,(PH*im)//1
    p,q = PH,0
    for n in range(FREQ):
        yield n,p,q
        p,q = (x*p-y*q)//PH,(x*q+y*p)//PH


def moments(poly):
    return [sum(x*(J//(j+m+1)) for j,x in enumerate(poly)) for m in range(37)]


def evaluate(values,start,width):
    u,v = width.numerator,width.denominator*4
    for n,p,q in powers(start):
        a,b,z = values[36],0,1
        for j in range(36,0,-1):
            z *= v*j
            a,b = values[j-1]*z-b*u*n,a*u*n
        yield width*Q(a*p-b*q,2*z*J*PH*TRACE)


def parse(traces,kappa,nu):
    left = -floor(Q("4.8707084491"),2**40)
    first = left
    limits = kappa.denominator,nu.denominator
    centers = [[Q() for j in range(FREQ)] for k in limits]
    absolute = [Q(),Q()]
    gram = [[Q(),Q()],[Q(),Q()]]
    assert len(traces)==79
    for index,piece in enumerate(sorted(traces,key=lambda r:int(r["j"]))):
        assert int(piece["i"])==78-index and Q(piece["left"])==left
        width = Q(piece["width"])
        assert 0<width<=Q(1,8) and abs(left)<=5
        x,y,u = [list(map(int,piece[name].split())) for name in ("X","Y","U")]
        assert len(x)==len(y)==len(u)==17
        polynomials = [[v*d-a*k.numerator for a,v in zip(x,f)]
                       for d,k,f in zip(limits,(kappa,nu),(y,u))]
        for j,(poly,d) in enumerate(zip(polynomials,limits)):
            sums = moments(poly)
            absolute[j] += width*Q(sum(abs(p)*(J//(k+1)) for k,p in enumerate(poly)),TRACE*J*d)
            centers[j] = [a+b/d for a,b in zip(centers[j],evaluate(sums,left,width),strict=True)]
            for k,other in enumerate(polynomials):
                area = sum(r*s for r,s in zip(sums,other))
                gram[j][k] += width*Q(area,d*limits[k]*J*TRACE**2)
        left += width
    assert left==-first and gram[0][1]==gram[1][0]
    return list(zip(*centers)),absolute,gram


def modes(raw,absolute):
    saved = read("modes")
    assert len(saved)==FREQ
    ans = []
    for i,((b,y),record) in enumerate(zip(raw,saved,strict=True)):
        assert int(record["n"])==i
        lower = [floor(b,M),floor(y,M)]
        e = Q(1,W)+ERR*Q(4+5*i,4)
        excess = [Q(1,M)-floor(-v*e/2,M) for v in absolute]
        row = tuple(map(Q,(record[key] for key in ("B","I","eB","eI"))))
        assert list(row)==lower+excess
        ans.append(row)
    return ans


def trial(n,vals,g,source):
    t = 2*Q(314160,100000)*(1+ERR)
    def full(a):
        return sqrt(t*(g[1][1]+2*a*g[1][0]+a*a*g[0][0]))
    h,b = source["eps_H_shared"][1],source["eps_B"][1]
    low,high = [],[]
    for j in range(n+1):
        m = 1 if j==0 else 2
        u = sqrt(Q(16,16+j*j),0)
        low.append(m*u)
        high.append(m*(u+Q(1,W)))
    def r(j):
        f,s,y,z = vals[j]
        return (f,s+4*f,y,z+4*y)
    bb,bh,hh,r1,r2,lo = [Q()]*6
    for i,a in enumerate(low):
        y,x,u,v = r(i)
        bb += a*y*y
        bh += a*x*y
        hh += a*x*x
        r1 += (1+(i>0))*u*u
        r2 += (1+(i>0))*v*v
        lo += a*max(0,abs(y)-u)**2
    denom = sqrt(lo,0)-b
    out = {"denominator":denom}
    if denom<=0:
        return out
    opt = -bh/bb
    L = sqrt((bb*hh-bh**2)/bb,0)
    maximum = (full(4)+h)/denom
    lower = L-(sqrt(r2)+h)-maximum*(sqrt(r1)+b)


    R = full(4+opt)
    resolved = weighted = Q()
    for i,a in enumerate(high):
        y,x,u,v = r(i)
        z = abs(x+opt*y)
        error = v+abs(opt)*u
        weighted += a*(z+error)**2
        resolved += (1+(i>0))*max(0,z-error)**2
    remaining = R**2-sqrt(resolved,0)**2
    assert remaining>=0
    def upper(total):
        return sqrt(sqrt(weighted)**2+sqrt(Q(16,16+(n+1)**2))*total)+h+abs(opt)*b
    limit = upper(remaining)
    assert limit>0 and lower<=limit
    out.update(beta=opt,L=L,M=maximum,full=R,tail=remaining,lower=lower,upper=limit,
               cost_low=source["numerator"][0]/limit,stress_low=source["numerator"][0]/upper(R*R))
    if lower>0:
        out["cost_high"] = source["numerator"][1]/lower
    return out


def forecasts(source,values,trials):
    table = {}
    slopes = {}
    for r in read("slopes"):
        if (r["moving"],r["slabs"])==("1","16"):
            slopes[int(r["freq"]),r["test"]] = Q(r["lower"]),Q(r["upper"])
    for i,name in product((0,4),("B","I")):
        j = int(name=="I")
        left,right = slopes[i,name]
        y = values[i][j]
        e = values[i][j+2]+source["eps_"+name][1]
        table[f"overlap_{name}{i}"] = min(y+e-left,right-y+e)
        table[f"reverse_{name}{i}"] = max(-right-y-e,y-e+left)
    assert min(table.values())>0
    u,v = slopes[0,"B"]
    assert u*v>0
    frac = min(u*u,v*v)/source["norm_B"][1]**2
    assert 0<frac<=1
    table["strict_ratio_minus_one"] = sqrt(1+(sqrt(Q(17,16),0)-1)*frac,0)-1
    for n,value in trials.items():
        table["positive_"+str(n)] = value.get("lower",Q(0))
    f,t = trials[4],trials[64]
    if "cost_high" in t:
        table["cost_low"] = t["cost_low"]-Q(77,50)
        table["cost_high"] = Q(46,25)-t["cost_high"]
        table["ratio"] = t["cost_low"]-Q(13,10)*source["C0"][1]
        table["subtract"] = t["cost_low"]-t["stress_low"]
        if "cost_high" in f:
            table["width"] = f["cost_high"]-t["cost_high"]-f["cost_low"]+t["cost_low"]
    return table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    args = parser.parse_args()
    source = {r["item"]:(Q(r["lower"]),Q(r["upper"])) for r in read("adjoint")}
    for k in ("kappa","nu","eps_B","eps_I","eps_H_shared"):
        assert source[k][0]==source[k][1]
    verify_angles()
    raw,absolute,gram = parse(read("traces"),source["kappa"][0],source["nu"][0])
    vals = modes(raw,absolute)
    trials = {2**i:trial(2**i,vals,gram,source) for i in range(2,7)}
    expected = {(n,key):v for n,t in trials.items() for key,v in t.items()}
    for row in read("bounds"):
        v = expected.pop((int(row["cutoff"]),row["item"]))
        assert (Q(row["lower"]),Q(row["upper"]))==(floor(v),above(v))
    assert not expected
    wishes = forecasts(source,vals,trials)
    misses = [k for k,v in wishes.items() if v<=0]
    for row in read("controls"):
        v = wishes.pop(row["test"])
        assert Q(row["margin"])==floor(v) and int(row["passed"])==int(v>0)
    assert not wishes
    if args.details:
        for n,row in trials.items():
            print(n,{k:float(v) for k,v in row.items()})
    print("225 verified",len(vals),"modes and",len(trials),"cutoffs. Misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
