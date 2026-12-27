"""Independently reconstruct short labels, circle coverage and phase forecasts."""
from collections import defaultdict
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import gcd, sqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent


def read(name):
    path=HERE/(name+".csv")
    if not path.is_file() and name in ("peaks","trials"):
        path=HERE.parent/"61-golden"/(name+".csv")
    with path.open() as f:
        yield from csv.DictReader(f)


def close(value,expected):
    assert abs(float(value)-float(expected))<1e-8,(value,expected)


def circle(x):
    return 360*abs((x+.5)%1-.5)


def verify_forecasts():
    phases=defaultdict(list)
    for r in read("peaks"):
        if (r["stride"],r["window"])==("2","80"):
            phases[int(r["id"])].append(float(r["turns"]))
    trials={int(r["id"]):r for r in read("trials")}
    expected=set(product(range(10),range(2,37)))
    selected=[]
    decimal=[]
    for r in read("forecasts"):
        i,b=int(r["id"]),int(r["base"])
        expected.remove((i,b))
        tr=trials[i]
        assert tr["w"]==r["w"] and tr["h"]==r["h"]
        times=phases[i]
        first=len(times)-145
        x=sum(times[j]-times[j-1] for j in range(first-35,first+1))/36%1
        model=(float(tr["carrier"])/float(tr["sigma"]))%1
        close(r["step"],x)
        close(r["model"],model)
        choices=[min((circle(k/n-x),n,k) for k in range(n)) for n in range(2,37)]
        err,_,digit=choices[b-2]
        assert r["label"][:2]=="0." and int(r["label"][2:],b)==digit
        close(r["fit_deg"],err)
        assert int(r["qualifies"])==(err<=1)
        q=b//gcd(digit,b)
        assert (int(r["numerator"]),int(r["period"]))==(digit*q//b,q)
        measured=[t-times[first] for t in times[first:]]
        returns=[circle(measured[q*j]) for j in range(1,5)]
        for j,d in enumerate(returns,1):
            close(r["return"+str(j)],d)
        assert int(r["pass4"])==(max(returns)<=2)
        for name,step in (("digit",digit/b),("mean",x),("model",model)):
            rms=sqrt(sum(circle(v-j*step)**2 for j,v in enumerate(measured))/144)
            close(r["rms_"+name],rms)
        assert int(r["selected"])==(min(choices)[1]==b)
        if r["selected"]=="1":
            selected.append(r)
        if b==10:
            decimal.append(r)
    assert not expected and len(selected)==10
    assert sum(int(r["qualifies"]) for r in selected)==10
    assert sum(int(r["qualifies"]) for r in decimal)==0
    assert sum(int(r["pass4"]) for r in selected)==0
    assert sum(float(r["return"+str(k)])<=2 for r in selected for k in range(1,5))==1
    assert sum(float(r["rms_digit"])<float(r["rms_mean"]) for r in selected)==4
    assert sum(float(r["rms_digit"])<float(r["rms_model"]) for r in selected)==1


def verify_coverage():
    expected=set(product([str(i) for i in range(2,37)]+["all"],(F(1,10),F(1),F(2))))
    for r in read("coverage"):
        name=r["base"]
        tolerance=F(r["tolerance"])
        expected.remove((name,tolerance))
        bases=range(2,37) if name=="all" else [int(name)]
        points=[F(k,b) for b in bases for k in range(b)]
        assert len(points)==int(r["labels"]) and len(set(points))==int(r["distinct"])
        assert len(points)-len(set(points))==int(r["duplicates"])
        # Make three copies on a line, clip and merge instead of adding gap lengths.
        intervals=[]
        for x in points:
            for center in (x-1,x,x+1):
                a=max(0,center-tolerance/360)
                b=min(1,center+tolerance/360)
                if a<b:
                    intervals.append((a,b))
        total=last=F(0)
        for a,b in sorted(intervals):
            if b>last:
                total+=b-max(last,a)
                last=b
        assert total==F(int(r["numerator"]),int(r["denominator"]))
        close(r["fraction"],total)
        if name=="all":
            assert len(set(points))==396
            assert total=={F(1,10):F(11,50),1:F(858971,942480),2:F(121,126)}[tolerance]
    assert not expected


def verify_controls():
    expected=set(product(("golden","decimal_angle"),range(2,37),range(1,7)))
    with localcontext() as ctx:
        ctx.prec=65
        for r in read("controls"):
            name,b,d=r["input"],int(r["base"]),int(r["digits"])
            expected.remove((name,b,d))
            n=b**d
            assert n==int(r["bins"]) and len(r["rounded"])==d+2
            k=int(r["rounded"][2:],b)
            p,q=int(r["numerator"]),int(r["period"])
            assert gcd(p,q)==1 and k*q==n*p
            if name=="golden":
                formula=r["exact"][1:].replace("-sqrt("," ").replace("))/"," ")
                assert [int(a,b) for a in formula.split()]==[3,5,2]
                x=(Decimal(3)-Decimal(5).sqrt())/2
                assert not r["finite_digits"]
                assert abs(Decimal(k)-x*n)<Decimal(".5")
                if b==12 and d in (2,3,4):
                    assert r["rounded"]=="0.47".ljust(2+d,"0") and (p,q)==(55,144)
            else:
                a,c=[int(token,b) for token in r["exact"].split("/")]
                assert (a,c)==(55,144) and int(r["finite_digits"] or 0)==(
                    2 if b%12==0 else 4 if b%6==0 else 0)
                assert -c//2<=c*k-a*n<c//2
                assert (p==55 and q==144)==(n%144==0)
                x=Decimal(55)/144
                assert float(r["original144"])==0
            close(r["change_deg"],360*(Decimal(k)/n-x))
            close(r["rounded144"],360*min((p*144)%q,(-p*144)%q)/q)
            close(r["original144"],circle(float(144*x)))
    assert not expected


def check():
    verify_forecasts()
    verify_coverage()
    verify_controls()
    print("66   Verified 350 forecasts, exact arc coverage and 420 rounded steps."
          " Ten training fits, none passed all four later returns.")


if __name__=="__main__":
    check()
