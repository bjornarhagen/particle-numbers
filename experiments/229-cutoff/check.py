"""Independent constrained-cost inversion and projection order checks."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 1<<96


def read(name):
    path = HERE/(name+".csv")
    if name=="half" and not path.is_file():
        path = HERE.parent/"225-halforder"/"bounds.csv"
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def bracket(lo,hi,a,b):
    left,right = Q(a),Q(b)
    assert (W*left).denominator==(W*right).denominator==1
    assert left<=lo<=hi<=right and (lo-left)*W<1 and (right-hi)*W<1
    return left,right


def invert(cost,g):
    if not g:
        return cost,cost
    # Invert on the finite branch via the atanh series in Horner form.
    w = 1-g*cost
    assert 0<w<1
    z = (1-w)/(1+w)
    u = z*z
    p = Q(0)
    for j in reversed(range(128)):
        p = p*u+Q(1,2*j+1)
    a = 2*z*p/g
    b = a+2*z*u**128/(257*g*(1-u))
    return a,b


def threshold_table():
    rows = [r for r in read("half") if r["cutoff"]=="64"]
    lower, = [Q(r["lower"])**2 for r in rows if r["item"]=="cost_low"]
    upper, = [Q(r["upper"])**2 for r in rows if r["item"]=="cost_high"]
    tests = {"unrestricted":2<lower<=upper<4}
    limits = {}
    finite = [[] for _ in range(5)]
    table = read("thresholds")
    assert len(table)==25
    caps = (Q(5,4),Q(4,3),Q(3,2),Q(2),Q(4))
    for p,row in enumerate(table):
        j,i = divmod(p,5)
        tag = f"{j}_{i}"
        g,r,k = map(Q,(row["g"],row["r"],row["k"]))
        assert (g,r)==(Q(j,4),caps[i])
        # Constrained maximum of 1−(2x²−1)² uses closest allowed x² to 1/2.
        delta = max(0,2/r-1)
        factor = Q(1)/(1-delta*delta)
        tests["opt_"+tag] = factor==k
        if 1-delta*delta<=g:
            assert row["class"]=="infinite"
            assert all(not row[a+"_"+b] for a in ("normalized","cost") for b in ("lo","hi"))
            continue
        finite[j].append(r)
        assert row["class"]=="finite"
        a,b = invert(factor,g)
        x,y = bracket(a,b,row["normalized_lo"],row["normalized_hi"])
        bracket(a*lower,b*upper,row["cost_lo"],row["cost_hi"])
        tests["width_"+tag] = 10**16*(y-x)<1
        if j:
            tests["linear_"+tag] = x>k
            tests["rises_"+tag] = limits[j-1,i][1]<a
        if (j,i-1) in limits:
            old = limits[j,i-1]
            tests["cap_"+tag] = old==(a,b) if i==4 else b<old[0]
        limits[j,i] = (a,b)
    tests["first"] = finite[3][:1]==[Q(3,2)]
    tests["none"] = not finite[4]
    return tests


def scales():
    tests = {}
    for n,r in zip((1,2,8,32,128),read("scales"),strict=True):
        eps = Q(1,n)
        target = 4+4*eps
        m = 2
        while (m-1)*eps<=target:
            m += 1
        expected = [eps,m,eps,eps-1,target,eps*(m-1),eps*(m-2),0]
        names = "epsilon derivatives graph loose target tail one_less equal_scale".split()
        assert [Q(r[k]) for k in names]==expected
        tests["graph_"+str(n)] = 0<eps<=1
        tests["tail_"+str(n)] = eps*(m-2)<=target<eps*(m-1) and target>0
    return tests


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    args = parser.parse_args()
    checks = threshold_table() | scales()
    count = len(checks)
    misses = [key for key in checks if not checks[key]]
    for r in read("controls"):
        assert int(r["passed"])==int(checks.pop(r["test"]))
    assert not checks
    if args.details:
        for r in read("thresholds"):
            line = r["class"] if not r["cost_lo"] else tuple(float(Q(r[k])) for k in ("cost_lo","cost_hi"))
            print(r["g"],r["r"],line)
    print("229 verified",count,"comparisons. Misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
