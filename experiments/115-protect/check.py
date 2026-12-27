"""Independent rational checker for the energy budget and archived two-layer states."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, Inexact, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, groupby
from math import isclose, isqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
EPS = F("0.000001")
PAD = F("0.0001")
PI0 = F("3.141592653589793")
QUANTUM = 2**40


def data(name,folder="115-protect"):
    with (HERE.parent/folder/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def near(x,y):
    assert isclose(float(x),float(y),abs_tol=2e-10,rel_tol=2e-11),(x,y)


def down(q):
    n = isqrt(q.numerator*q.denominator*10**32)//q.denominator
    t = F(n,10**16)
    assert t*t<=q<(t+F(1,10**16))**2
    return t


def up(q):
    t = down(q)
    return t if t*t==q else t+F(1,10**16)


@lru_cache(None)
def barrier(L,m):
    # Rational witness from 106. Check the lower bound again for new lengths.
    nu = PI0*max(0,2*m-1)/L
    low,Q = 2*nu**2,1-nu**2
    below,above = low,Q
    if below>=above:
        return Q,down(low),up(low),None,F(0)
    for _ in range(40):
        t = (above+below)/2
        p = L*(1-t)**2/4
        z2 = t-low
        q = PI0*(2*m-1)*nu*Q-L*nu**2*(2-3*nu**2)/4
        q += down(2*z2)*(3*Q*(t+low)-t*z2)/(3*t)
        if p<q:
            above = t
        else:
            below = t
    return Q,down(low),up(low),t,min(p,q)


def audit(row,L,h,d,gamma,winding,H,minimum):
    a = (2*h*h-2*d*d-d*d*h*h)/(2*h*h)
    assert a>0 and H>0 and 0<d*gamma<=2
    J = H*F("1.04")
    A = 2*J/a
    D = up(d*d*A/h)
    S0 = up(1+2*up(J/h)+d*d*A/(4*h))
    E = max(J*(6+h*h)/6,d*d*A*(up(J/h)/4+d*d*A/(64*h)))
    R0 = up(1+2*up(E/L))
    S1 = F(row["S1"])
    def adequate(s):
        return s>R0 and down(F(2))*(s-R0)*(s*s+s*R0+R0*R0-3)>3*E
    assert (1000*S1).denominator==1 and adequate(S1) and not adequate(S1-F(1,1000))
    S = min(S0,S1)
    M = S+D/2
    lam = 4*a-3*d*d*(M*M-1)
    eta = (2*a-d*d*(M*M-1))/(2*a)
    xi = (2*a+d*d)/(2*a)
    gap = gamma*lam**2-8*d*S*D
    good = (lam>0 and eta>0 and gamma>8*d*S*D/lam**2 and eta*J>xi*H)
    Q,rlo,r,t,B = barrier(L,abs(winding))
    star = max(D/2,r)
    correction = up(F(2))*Q*(star-rlo)
    direct = J*(6+h*h)*(2+d*d*(M*M-1))/(12*a)
    midpoint = E+d*d*A/8
    first = good and t is not None and minimum-r>EPS and B-direct>EPS
    second = (good and t is not None and t>=star**2 and minimum-D/2-star>EPS
              and B-correction-midpoint>EPS)
    names = "H lower J a D E0 S0 R0 S1 S M lambda eta xi drag r R2 barrier loss direct_energy mid_energy"
    values = H,minimum,J,a,D,E,S0,R0,S1,S,M,lam,eta,xi,gap,r,t,B,correction,direct,midpoint
    for name,value in zip(names.split(),values,strict=True):
        if value is not None:
            near(row[name],value)
        else:
            assert row[name]==""
    assert (good,first,second)==tuple(int(row[k]) for k in ("induction","direct","midpoint"))
    return first,second


def norm2(z):
    return z[0]*z[0]+z[1]*z[1]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def measure(u,b,h,d):
    # Exact decimal midpoint ledger. The caller traps inexact arithmetic.
    assert len(u)==len(b)
    w = [((x[0]+y[0])/2,(x[1]+y[1])/2) for x,y in zip(u,b)]
    v = [((x[0]-y[0])/d,(x[1]-y[1])/d) for x,y in zip(u,b)]
    K = G = J = P = turns = 0
    A2 = D2 = X2 = 0
    low,scale = 10**8,1
    for i,(x,y) in enumerate(zip(u,b)):
        z = u[i-1]
        K += norm2(v[i])
        G += norm2(sub(w[i],w[i-1]))
        J += norm2(sub(v[i],v[i-1]))
        P += (1-x[0]*y[0]-x[1]*y[1])**2+(x[0]*y[1]-x[1]*y[0])**2
        A2 = max(A2,norm2(x),norm2(y))
        D2 = max(D2,norm2(sub(x,y)))
        dist = norm2(sub(x,z))
        X2 = max(X2,dist,norm2(sub(y,b[i-1])))
        if not dist:
            n,q = norm2(x),1
        else:
            cross = z[0]*x[1]-z[1]*x[0]
            turns += int(z[0]>=0>x[0] and cross>0)-int(z[0]<0<=x[0] and cross<0)
            dot = x[0]*z[0]+x[1]*z[1]
            if dot<min(norm2(x),norm2(z)):
                n,q = cross*cross,dist
            else:
                n,q = min(norm2(x),norm2(z)),1
        if n*scale<low*q:
            low,scale = n,q
    H = h*((2-d*d)*K+P)/4+(4*G-d*d*J)/(8*h)
    bounds = tuple(up(F(t)) for t in (A2,D2,X2))
    return F(H),down(F(low)/F(scale)),turns,bounds


def past72(row,lines):
    with localcontext() as ctx:
        ctx.prec = 500
        ctx.traps[Inexact] = True
        h,d,g = (Decimal(row[k]) for k in ("h","dt","gamma"))
        fields = {r["channel"]:list(map(Decimal,r["values"].split())) for r in lines}
        u,v = [list(zip(fields[k+"r"],fields[k+"i"],strict=True)) for k in "uv"]
        assert len(u)==len(v) and h*len(u)==256
        old = []
        for i,x in enumerate(u):
            L,R = u[i-1],u[(i+1)%len(u)]
            force = 1-norm2(x)
            acc = [(L[j]+R[j]-2*x[j])/(h*h)+force*x[j]-g*v[i][j] for j in (0,1)]
            old.append(tuple(x[j]-d*v[i][j]+d*d*acc[j]/2 for j in (0,1)))
        H,r,w,_ = measure(u,old,h,d)
    assert int(row["turns"])==w
    near(H,row["half"])
    return H,r


def history():
    old = list(data("legacy"))
    assert len(old)==7566
    fields = groupby(data("final","72-slips"),key=lambda r:r["id"])
    def check(row,study,L,source,H,lower):
        assert int(row["study"])==study and row["id"]==source["id"] and int(row["L"])==L
        assert int(row["winding"])==int(source["turns"])
        h,d,g = (F(source[k]) for k in ("h","dt","gamma"))
        assert (h,d,g)==tuple(F(row[k]) for k in ("h","d","gamma"))
        audit(row,L,h,d,g,int(row["winding"]),H,lower)
    for row,x,(idx,lines) in zip(old[:78],data("trials","72-slips"),fields,strict=True):
        assert idx==x["id"]
        check(row,72,256,x,*past72(x,lines))
    launched = (x for x in data("trials","103-neighborhoods") if x["mark"]!="library")
    for row,x in zip(old[78:],launched,strict=True):
        check(row,103,int(x["width"])*int(x["n"]),x,F(x["half"])+EPS,F(x["late_edge"])-EPS)
    return old


def controls():
    rows = list(data("controls"))
    assert len(rows)==8
    h = d = F(1,8)
    gamma = F(".06")
    kinetic = gradient = 0
    for j,row in enumerate(rows):
        assert int(row["site"])==j
        old,u,new = (tuple(F(row[k+"_"+part])/5 for part in ("re","im"))
                     for k in ("previous","current","next"))
        assert old==new and u!=new and norm2(u)==norm2(new)==1
        neighbors = [tuple(F(rows[k%8]["current_"+p])/5 for p in ("re","im")) for k in (j-1,j+1)]
        for k in (0,1):
            residual = (new[k]-2*u[k]+old[k])/d**2+gamma*(new[k]-old[k])/(2*d)
            assert residual==(neighbors[0][k]+neighbors[1][k]-2*u[k])/h**2
        kinetic += norm2(sub(u,old))/(2*d*d)
        gradient -= norm2(sub(neighbors[0],u))/(2*h*h)
        assert F(row["kinetic"])==kinetic/(j+1) and F(row["gradient"])==gradient/(j+1)
        assert F(row["potential"])==0 and F(row["a"])==1-(d/h)**2-d*d/2<0
    assert kinetic>0 and kinetic+gradient==0


def patterns():
    def shift(x):
        return min(tuple(sorted((a-b)%27 for a in x)) for b in x)
    def reverse(x):
        return shift([-i for i in x])
    def deck(x):
        return Counter(sum(1<<r for r in range(7) if (i+r)%27 in x) for i in range(27))
    groups = defaultdict(list)
    for subset in combinations(range(1,27),5):
        x = (0,)+subset
        if x==shift(x) and x<=reverse(x):
            groups[tuple(sorted((a-b)%27 for a in x for b in x))].append(x)
    expected = Counter({k:2*(k.bit_count()%2)-1 for k in range(128) if k&81==k})
    result = []
    for a,b in sorted(pair for g in groups.values() for pair in combinations(g,2)):
        for x,y in ((a,b),(b,a),(reverse(a),reverse(b)),(reverse(b),reverse(a))):
            diff = deck(x)
            diff.subtract(deck(y))
            if diff==expected:
                result.extend((x,y))
    assert len(result)==14
    return result


def stored_box(index,states,L,h,d):
    with localcontext() as ctx:
        ctx.prec = 500
        ctx.traps[Inexact] = True
        pair = {}
        for side in ("previous","current"):
            r = next(states)
            assert int(r["id"])==index and r["side"]==side
            pair[side] = [tuple(Decimal(val)/QUANTUM for val in t)
                          for t in zip(r["real"].split(),r["imag"].split(),strict=True)]
            assert len(pair[side])*h==L
        H,edge,w,(A,D,X) = measure(pair["current"],pair["previous"],Decimal(str(float(h))),Decimal(str(float(d))))
    e = F(1,QUANTUM)
    q = (A+e)**2-A*A
    error = L*(((D+2*e)**2-D*D)/(2*d*d)+((X+2*e)**2-X*X)/(2*h*h)
               +((1+A*A+q)**2-(1+A*A)**2)/4)
    return w,edge-e,H,error


def check_run(r,points,states,masks,prior):
    i = int(r["id"])
    if i<56:
        expected = ("even",216,2.235,.061) if i<28 else ("septic",162,1.925,.079)
        assert int(r["mask"])==i%28//2 and tuple(map(int,r["marks"].split()))==masks[i%28//2]
        h,d = (F(1,16),F(1,40)) if i%2 else (F(1,8),F(1,20))
        energy = .5*expected[1]*expected[2]**2
    else:
        old = prior[1133+i-56]
        assert int(r["mask"])==int(old["id"]) and r["marks"]==""
        expected = "split",256,float(old["strength"]),.08
        h,d = F(1,32),F(1,80)
        energy = float(old["energy0"])
    assert expected==(r["family"],int(r["L"]),float(r["strength"]),float(r["gamma"]))
    assert h==F(r["h"]) and d==F(r["d"])
    gamma = F(r["gamma"])
    L = expected[1]
    near(energy,r["energy0"])
    near(r["charge0"],0)
    near(float(r["half0"]),energy*(1+float(gamma*d)/2)**2)
    residual = float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"])
    assert float(r["work"])>=0 and abs(residual)<=float(r["error"])+1e-9
    logs = np.array(r["events"].split(),dtype=int).reshape(-1,5)
    assert np.all(np.diff(logs[:,0])>0) and np.all(logs[:,1:]>=0)
    assert np.all((logs[:,0]>0)&(logs[:,0]<=320/d)) and len(logs)<=int(r["count"])
    change = logs[:,1]-logs[:,2]
    assert np.array_equal(change,logs[:,3]-logs[:,4])
    assert int(r["last_change"])==int(logs[change!=0,0].max(initial=0))
    assert int(r["last_event"])==int(logs[:,0].max(initial=0))
    assert int(r["turns"])==change.sum()
    resolved = (int(r["angle"])==int(r["turns"]) and int(r["bad"])==int(r["mismatch"])==0
                and float(r["error"])<1e-6 and abs(float(r["max_charge"])-float(r["charge0"]))<1e-6)
    assert resolved==int(r["resolved"])
    checks = []
    for time in range(0,321,5):
        row = next(points)
        assert (int(row["id"]),int(row["time"]))==(i,time)
        m = int(row["winding"])
        assert m==change[logs[:,0]<=time/d].sum()
        assert audit(row,L,h,d,gamma,m,F(row["half"])+PAD,F(row["chord"])-PAD)==(
            int(row["direct"]),int(row["midpoint"]))
        checks.append(row)
    assert checks[0]["half"]==r["half0"] and checks[-1]["half"]==r["half"]
    firsts = [next((int(v["time"]) for v in checks if int(v[tag])),-1) for tag in ("direct","midpoint")]
    assert firsts==[int(r[k]) for k in ("first_direct","first_midpoint")]
    chosen = min((x for x in firsts if x!=-1),default=320)
    assert chosen==int(r["chosen"])
    row = checks[chosen//5]
    w,edge,H,err = stored_box(i,states,L,h,d)
    assert w==int(r["box_winding"])
    for key,x in (("box_chord",edge),("box_H",H),("box_error",err)):
        near(x,r[key])
    ok = (w==int(row["winding"]) and edge>0 and edge>=F(row["chord"])-PAD and H+err<=F(row["half"])+PAD)
    assert int(r["box_ok"])==ok
    verified = ok and int(r["repeat"]) and resolved and max(firsts)>=0
    assert int(r["verified"])==verified
    return checks


def tally(group):
    return Counter((int(r["direct"]),int(r["midpoint"])) for r in group)


def verify(details=False):
    csv.field_size_limit(8_000_000)
    controls()
    archived = history()
    masks = patterns()
    prior = {int(r["id"]):r for r in data("trials","92-saddle") if r["id"] in ("1133","1134")}
    points,states = data("checkpoints"),data("states")
    trials = list(data("trials"))
    assert len(trials)==58
    all_checks = []
    for i,row in enumerate(trials):
        assert int(row["id"])==i
        all_checks.append(check_run(row,points,states,masks,prior))
    assert next(points,None) is None and next(states,None) is None
    if details:
        for study in ("72","103"):
            for h,d in sorted({(r["h"],r["d"]) for r in archived if r["study"]==study}):
                print(study,h,d,tally([r for r in archived if (r["study"],r["h"],r["d"])==(study,h,d)]))
        for r in trials:
            print("Trial",*(r[k] for k in ("id","turns","first_direct","first_midpoint","chosen","verified")),
                  "last change/event",*(float(r["d"])*int(r[k]) for k in ("last_change","last_event")))
    print("115  Checked 7,566 archived tests and 58 two-layer boxes.",
          f"{sum(int(r['verified']) for r in trials[:56])}/56 new runs protected by 320.")
    return archived,trials,all_checks


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    verify("--details" in sys.argv)
