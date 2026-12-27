"""Independent geometry, sensor, and prediction checks. Run with --details for scores."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
from math import isclose, isfinite
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SETTINGS = [(1/2**k,1) for k in range(4,-1,-1)]+[(1/8,2),(1/2,2),(1.,2)]
SENSORS = ("at0","mid","end","late")
PARTS = ("direct0","direct_mid","direct","direct_late")


def table(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        for row in csv.DictReader(f):
            assert None not in row and None not in row.values()
            yield row


def geometry():
    for ell in (3,5,7):
        a = {0,6,12}
        yield ("sparse",3,3,ell,9*ell,a|set(range(1,9*ell,9)),a|set(range(7,9*ell,9)))
    for p,q,ell in product((3,5,7),repeat=3):
        n = p*q*ell
        a = {2*p*i for i in range(q)}
        b = {(i+q*j)*p+k for j in range(ell) for i in range(0,q-2,2) for k in range(1,p)}
        b.update((q*j+q-2)*p+k for j in range(ell) for k in range(1,p,2))
        yield ("main",p,q,ell,n,a|b,a|{u+p for u in b})
    for n in (15,16):
        orbits = set()
        for positions in combinations(range(n),6):
            bits = "".join("1" if j in positions else "0" for j in range(n))
            canonical = max(s[i:]+s[:i] for i in range(n) for s in (bits,bits[::-1]))
            orbits.add(tuple(i for i,v in enumerate(canonical) if v=="1"))
        classes = defaultdict(list)
        for a in sorted(orbits):
            code = tuple(sorted((u-v)%n for u in a for v in a))
            classes[code].append(a)
        pairs = sorted((a,b) for group in classes.values() for a,b in combinations(group,2))
        assert len(pairs)=={15:25,16:37}[n]
        for a,b in pairs:
            yield "holdout",0,0,0,n,set(a),set(b)


def matrix(n,a):
    # Each row reads toward decreasing slot labels, newest bit first.
    x = np.zeros(n,dtype=np.int64)
    x[list(a)] = 1
    return x[np.subtract.outer(np.arange(n),np.arange(n))]


def polynomial(a,t):
    return sum(np.convolve(np.convolve(v,v),v) for v in a[:,:t])


def word_table(a,t,fold):
    return Counter(min(v,v[::-1]) if fold else v for v in map(bytes,a[:,:t].astype(np.uint8)))


def half_signs(c):
    size = len(c)-1
    return tuple(sum(int(y) << (size-i) for i,y in enumerate(d)) for d in (c,c[::-1]))


def check_patterns(rows):
    cases = []
    for i,(spec,d) in enumerate(zip(geometry(),rows,strict=True)):
        kind,p,q,ell,n,X,Y = spec
        assert kind==d["family"]
        assert [int(d[k]) for k in ("id","p","q","ell","n","marks")]==[i,p,q,ell,n,len(X)]
        assert list(map(int,d["X"].split()))==sorted(X)
        assert list(map(int,d["Y"].split()))==sorted(Y)
        a,b = matrix(n,X),matrix(n,Y)
        assert len(X)==len(Y)
        assert np.array_equal(a[:,0]@a,b[:,0]@b)
        # Count complete prefixes algebraically. At the first difference
        # the positions of the nonzero coefficients encode the interior slots.
        w = int(d["w"])
        assert 2<=w<n
        for t in range(1,w+1):
            assert np.array_equal(polynomial(a,t),polynomial(b,t))
            assert word_table(a,t,False)==word_table(b,t,False)
        assert int(d["word"])==w+1
        assert word_table(a,w+1,False)!=word_table(b,w+1,False)
        fold = next(t for t in range(w+1,n+1) if word_table(a,t,True)!=word_table(b,t,True))
        assert fold==int(d["folded"])
        c = polynomial(a,w+1)-polynomial(b,w+1)
        assert c.any() and (c%6==0).all()
        assert not c[:w+1].any() and not c[2*w:].any()
        coeff = list(map(int,c[2*w-1:w:-1]//6))
        assert coeff==list(map(int,d["triple"].split()))
        K = sum(coeff)
        assert K==int(d["K"])
        if kind=="main":
            assert w==2*p and coeff==[int(j%2==0) for j in range(1,2*p)]
        elif kind=="sparse":
            assert (w,coeff)==(6,[0,0,0,1,0])
        signs = half_signs(c)
        assert signs==tuple(int(d[k]) for k in ("first_half","first_half_mirror"))
        full = np.array_equal(polynomial(a,n),polynomial(b,n))
        assert int(full)==int(d["lap_equal"]) and (full or kind=="holdout")
        r = Kr = 0
        later = None
        if not K:
            gap = (np.sum(a.cumsum(axis=1)**3,axis=0)-np.sum(b.cumsum(axis=1)**3,axis=0))
            assert not gap[:w+1].any()
            r = int(np.flatnonzero(gap)[0]) if gap.any() else n//2
            Kr = int(gap[r])//6
            assert 6*Kr==gap[r] and w<r<n
            later = half_signs(polynomial(a,r+1)-polynomial(b,r+1))
        assert (r,Kr)==(int(d["r"]),int(d["Kr"]))
        cases.append(dict(id=i,family=kind,n=n,w=w,K=K,r=r,Kr=Kr,
                          signs=signs,later=later,fold=fold,full=full))
    assert len(cases)==92
    holds = cases[30:]
    assert Counter(np.sign(g["K"]) for g in holds)=={1:50,-1:5,0:7}
    assert sum(g["signs"][0]*g["signs"][1]<0 for g in holds if not g["K"])==6
    assert sum(bool(g["Kr"]) for g in holds)==5
    return cases


def modes(D,e):
    yield from (("base",2**j) for j in range(4,8))
    yield "step",64
    if D in (1/16,1/8,1) and e==1:
        yield from ((control,64) for control in ("mirror","reverse","linear"))


def check_readings(cases,rows):
    readings = {}
    stats = Counter()
    for d in rows:
        side,mode = d.pop("side"),d.pop("mode")
        i,cells = int(d.pop("id")),int(d.pop("cells"))
        e,D = int(d.pop("eps")),float(d.pop("D"))
        key = (i,D,abs(e),mode,cells,side)
        assert key not in readings and 0<=i<len(cases)
        v = {k:float(b) for k,b in d.items() if b!=""}
        assert all(isfinite(x) for x in v.values())
        assert v["h"]==D/cells and v["dt"]==v["h"]/(4 if mode=="step" else 2)
        assert (e<0)==(mode=="reverse")
        assert v["error"]>=0 and v["charge"]>=0
        for field in ("error","charge"):
            stats[field]=max(stats[field],v[field])
        for j,m in enumerate(SENSORS):
            c = PARTS[j]
            a = c.replace("direct","radial")
            if j==3 and not cases[i]["r"]:
                assert all(k not in v for k in (m,c,a))
                continue
            stats["force"]=max(stats["force"],abs(v[m]-v[c]-v[a]))
            if mode=="linear":
                assert v[c]==v[a]==0
        readings[key]=v
    assert len(readings)==9016
    for g in cases:
        for D,e in SETTINGS:
            scale = (e*D)**3*D**2/(640*g["n"])
            for mode,q in modes(D,e):
                def pair(k):
                    return [readings[g["id"],D,e,k,q,s] for s in "XY"]
                x,y = pair(mode)
                for m,c in zip(SENSORS,PARTS,strict=True):
                    if m not in x:
                        continue
                    a = c.replace("direct","radial")
                    discrepancy = (x[m]-y[m])-(x[c]-y[c])-(x[a]-y[a])
                    stats["force_units"]=max(stats["force_units"],abs(discrepancy)/scale)
                    if mode in ("mirror","reverse","linear"):
                        factor = {"mirror":1,"reverse":-1,"linear":0}[mode]
                        drift = max(abs(u[m]-factor*v[m])
                                    for u,v in zip((x,y),pair("base"),strict=True))
                        stats[mode]=max(stats[mode],drift)
    return readings,stats


def sign(v):
    return "+" if v>0 else ("-" if v<0 else "tie")


def observed(values,z):
    votes = {sign(v) if abs(v)>z else "tie" for v in values}
    return votes.pop() if len(votes)==1 else "unresolved"


def score(prediction,result):
    if result=="unresolved":
        return result
    if result=="tie":
        return "correct tie" if prediction=="tie" else "unexpected tie"
    if prediction=="tie":
        return "missed difference"
    return "correct direction" if prediction==result else "wrong direction"


def check_tests(cases,readings,rows):
    scored = []
    seen = set()
    for row in rows:
        d = dict(row)
        i,D,e,probe = int(d.pop("id")),float(d.pop("D")),int(d.pop("eps")),d.pop("probe")
        key = i,D,e,probe
        g = cases[i]
        assert key not in seen and (D,e) in SETTINGS and probe in ("end","late")
        seen.add(key)
        first = probe=="end"
        w,K = (g["w"],g["K"]) if first else (g["r"],g["Kr"])
        assert w>0
        def diff(field=probe,q=128,mode="base"):
            args = i,D,e,mode,q
            return readings[(*args,"X")][field]-readings[(*args,"Y")][field]
        # Integrate (t-s)(s-t0)^3 by its two antiderivatives, retaining
        # the mean source time for the damping correction.
        a = D/2
        S = e**3/g["n"]*(a**5/4-a**5/5)
        T = w*a
        average = T-a+(a**6/5-a**6/6)/(a**5/4-a**5/5)
        L = S*max(1,abs(K))
        ideal = -K*S
        predicted = ideal*(1-.04*(T+2*average))
        extra = "" if first else "_late"
        values = {f"grid{q}":diff(q=q) for q in (16,32,64,128)}
        checks = [values["grid128"],values["grid64"],diff(q=64,mode="step")]
        values.update(dict(width=w,K=K,scale=S,expected=ideal,damped=predicted,
                           direct=diff("direct"+extra),radial=diff("radial"+extra),
                           error=abs(diff()-ideal)/L,step=checks[2],
                           mesh=abs(checks[0]-checks[1])/L,clock=abs(checks[1]-checks[2])/L))
        if first:
            values.update(dict(at0=diff("at0"),mid=diff("mid"),precursor=abs(diff("at0"))/L,
                               mid_error=abs(diff("mid")-ideal/32)/L))
        else:
            assert all(d.pop(k)=="" for k in ("at0","mid","precursor","mid_error"))
        for k,v in values.items():
            tol = 1e-14 if k in ("error","mid_error") else 1e-26
            assert isclose(float(d.pop(k)),v,rel_tol=2e-14,abs_tol=tol), (key,k,v,row[k])
        scores = {}
        for k,z in (("relative",S/4),("fine",1e-12),("coarse",1e-10)):
            scores[k]=observed(checks,z)
            assert d.pop(k)==scores[k]
        assert not d
        values.update(scores)
        for q in (16,32,64,128):
            values[f"error{q}"] = abs(diff(q=q)-ideal)/L
            if first:
                values[f"precursor{q}"] = abs(diff("at0",q))/L
        values.update(dict(id=i,family=g["family"],D=D,eps=e,probe=probe,
                           corrected_error=abs(diff()-predicted)/L,
                           prior=sign(-K),tie="tie",majority="-",
                           front=sign(-g["signs"][0]),back=sign(-g["signs"][1]),
                           current_front=sign(-(g["signs"] if first else g["later"])[0]),
                           current_back=sign(-(g["signs"] if first else g["later"])[1])))
        scored.append(values)
    assert len(scored)==792
    return scored


def review():
    cases = check_patterns(table("patterns"))
    readings,stats = check_readings(cases,table("readings"))
    return cases,readings,stats,check_tests(cases,readings,table("tests"))


def report(rows,details):
    for D,e in SETTINGS:
        group = [v for v in rows if (v["D"],v["eps"])==(D,e)]
        nonzero = [v for v in group if v["K"]]
        print("D",D,"eps",e,"end errors",max(v["error"] for v in group),
              "leading vs damped on nonzero",*(max(v[k] for v in nonzero)
                                                for k in ("error","corrected_error")))
        for key in ("precursor","mid_error","mesh","clock"):
            print(key,max(v[key] for v in group if key in v))
        for name in ("error","precursor"):
            print(name,"16 through 128",*(max(v[name+str(q)] for v in group if name in v)
                                           for q in (16,32,64,128)))
        for family in ("structured","holdout","late"):
            subset = [v for v in group if ("late" if v["probe"]=="late" else
                      ("holdout" if v["family"]=="holdout" else "structured"))==family]
            for model in (("prior","tie","majority","front","back","current_front","current_back")
                          if details else ("prior",)):
                for resolution in (("relative","fine","coarse") if details else ("relative",)):
                    print(family,model,resolution,
                          dict(Counter(score(v[model],v[resolution]) for v in subset)))


if __name__=="__main__":
    patterns,records,stats,outcomes = review()
    print(len(patterns),"pairs",len(records),"field launches",len(outcomes),"comparisons")
    print("Sensor and ledger maxima",dict(stats))
    report(outcomes,"--details" in sys.argv)
