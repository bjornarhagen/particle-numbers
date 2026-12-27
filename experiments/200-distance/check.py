"""Independently test the weighted comparison against archived event cells."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import csv
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
REFS = {"124":"124-triples","139":"139-contact","148":"148-mixed","184":"184-longer"}


@lru_cache(None)
def get(name,ref=""):
    path = HERE/(name+ref+".csv")
    if not path.is_file():
        path = HERE.parent/REFS[ref]/(name+".csv")
    with path.open("r",newline="") as f:
        return list(csv.DictReader(f))


def force():
    h,d = Q(1,16),Q(1,40)
    r = Q(2)
    chi = (r+1/r)/2
    eta = (r-1/r)/(2*h)
    lam = 1+2*(chi-1)/h**2
    p = lam-lam**2*d**2/4
    w = 4*lam*eta**2/(4*lam-48)
    assert p>0 and 1>=d*d*(lam/2+chi/h**2) and 4*lam>48
    assert 133*p>=lam**2 and w*h**2>=133*d*d*chi*chi
    assert 132*chi*(1-d*d*lam/2)<w<=133*chi*(1-d*d*lam/2)
    shape = []
    for j in range(128):
        t = min(2*j+1,255-2*j)
        shape.append(t**3*(10*128**2-15*128*t+6*t*t))
    assert shape==shape[::-1]
    mean2 = Q(sum(shape),576)**2
    var = Q(sum(v*v for v in shape),576)-mean2
    geometric = Q(sum(v*v*4**(128-j) for j,v in enumerate(shape)),4**128-1)
    factor = Q(11*4003,5*4000)**2/(var*p)
    assert factor*128**10*Q(4,3)<1
    return factor*geometric


def rates():
    pref = force()
    found = {}
    for r in get("rates"):
        tag,variant = r["method"],r["profile"]
        key = tag,variant
        assert key not in found
        c = Q(r["rho"])
        rate = Q(r["rate"])
        assert 0<c<1 and (rate-1)/(rate+1)==c
        assert Q(r["U2"])=={"unit":Q(1),"pulse":pref}[variant]
        def high(x):
            if tag in ("rounded","prior"):
                return 1600*x*x>=133
            if tag=="square":
                return 1733*x*x>=133
            assert tag=="damped"
            # 1/rho = [sqrt((1+gamma²/(4b))(d²+1/b))+gamma/(2b)]/d.
            g,b = Q(3,50),133
            z = 1/(40*x)-g/(2*b)
            return z>0 and z*z<=(1+g*g/(4*b))*(Q(1,1600)+Q(1,b))
        assert high(c)
        if tag=="prior":
            assert c==Q(289,1000)
        else:
            assert (10**7*c).denominator==1 and not high(c-Q(1,10**7))
        found[key] = rate,Q(r["U2"])
    assert len(found)==8
    return found


@lru_cache(None)
def check_requirement(t,r,u,n):
    a = (u.numerator*r.numerator**t)<<84
    b = u.denominator*r.denominator**t
    assert b*4**(n-1)<=a<b*4**n
    return n


def cells(source,case):
    for r in get("patches",source):
        if r["case"]!=case:
            continue
        assert int(r["unresolved"])==0
        for sign,column in ((-1,"negative"),(1,"positive")):
            for _ in range(int(r[column])):
                yield int(r["tick"]),int(r["site"]),sign


def original():
    answer = {}
    lone = list(cells("124","026"))
    for g in range(13,19):
        width = 128*g
        for signs,family,index in (("++","g",0),("+-","r",0),("-+","r",1)):
            name = family+str(g)
            n = "148" if family=="r" else ("139" if g<15 else "184")
            tr, = [r for r in get("trials",n) if r["case"]==name]
            assert int(tr["peak_cap"])<=16*65536 and int(tr["safe_bits"])>=80
            hits = Counter()
            for t,j,s in cells(n,name):
                for x in (j,j+(2 if family=="r" else 1)*width):
                    if index*width+447<=x<=(index+1)*width+447:
                        hits[t,x-index*width-447,s] += 1
            shared = set()
            for i,left in enumerate(signs):
                for t,j,s in lone:
                    if left=="-":
                        j,s = 894-j,-s
                    offset = (j-447)%3456
                    offset -= (offset>1728)*3456
                    assert abs(offset)<width//2
                    offset += i*width
                    if 0<=offset<=width:
                        hits[t,offset,s] -= 1
                        shared.add((t,offset))
            assert min(hits.values())>=0
            prior = [r for r in get("contacts","184") if int(r["g"])==g and r["word"][1:3]==signs]
            assert len(prior)==4
            missed = 0
            for (t,j,s),u in hits.items():
                if not u:
                    continue
                assert (t,width-j) not in shared
                mate = hits[t,width-j,-s]
                answer[g,signs,t,j,s] = u,mate,min(j+447-639,width+256-448-j)
                missed += max(0,u-mate)
            for r in prior:
                assert int(r["extra"])==hits.total() and int(r["unpaired"])==missed
                assert int(r["contaminated"])==0
    return answer


def verify(details):
    choices = rates()
    widths = {}
    for row in get("widths"):
        key = row["method"],row["profile"]
        t = int(row["tick"])
        assert t in (2100,6000) and (key,t) not in widths
        n = check_requirement(t,*choices[key],int(row["distance"]))
        g = int(row["spacing"])
        assert 64*g-512<n<=64*g-448
        widths[key,t] = n,g
    assert len(widths)==16
    source = original()
    pending = {(key,slot) for key in choices for slot in source}
    stats = {key:Counter() for key in choices}
    margins = {key:{} for key in choices}
    for r in get("events"):
        key = r["method"],r["profile"]
        slot = int(r["g"]),r["signs"],int(r["tick"]),int(r["r"]),int(r["sign"])
        g,signs,t,_,_ = slot
        pending.remove((key,slot))
        actual = tuple(int(r[col]) for col in ("count","reflected","available"))
        assert actual==source[slot]
        qty,other,d = actual
        n = check_requirement(t,*choices[key],int(r["required"]))
        ok = int(r["pass"])
        assert int(r["clearance"])==d-n and ok==(d>=n)
        if ok:
            assert qty==other
        stats[key][g,signs=="++",ok] += qty
        margins[key][g] = min(d-n,margins[key].get(g,d-n))
    assert not pending
    for row in get("contacts","184"):
        g,signs = int(row["g"]),row["word"][1:3]
        if signs=="--":
            signs = "++"
        failed = sum(int(r["count"]) for r in get("events") if r["method"]=="prior"
                     and r["profile"]=="unit" and int(r["g"])==g and r["signs"]==signs
                     and r["pass"]=="0")
        assert int(row["unsafe"])==failed
    if details:
        for key in choices:
            print(*key,"at 2100 and 6000",widths[key,2100],widths[key,6000],
                  "minimum margins by spacing",margins[key])
            print("failed like/unlike",[(g,stats[key][g,True,0],stats[key][g,False,0]) for g in range(13,19)])
    print("200 checked",len(source),"signed extra cells and",len(choices),"estimates")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--details" in sys.argv)
