"""Independent geometry, assembly, winding and two-layer energy checks for 117."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
import importlib.util
from itertools import combinations
from math import isclose, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("check115",HERE.parent/"115-protect"/"check.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
S = 1<<40
BASE = (433,447,464)


def data(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def near(x,y):
    assert isclose(float(x),float(y),abs_tol=2e-9,rel_tol=1e-11),(x,y)


def geometry(gaps):
    n = sum(gaps)
    def pattern(reverse):
        steps = [(3,7,6,g-16) if reverse else (6,7,3,g-16) for g in gaps]
        distances = sum(steps,())
        return distances,tuple(sum(distances[:i]) for i in range(len(distances)))
    dx,x = pattern(False)
    dy,y = pattern(True)
    assert sum(dx)==sum(dy)==n and min(dx)>0
    for order in (dx,dx[::-1]):
        assert all(order[i:]+order[:i]!=dy for i in range(len(order)))
    def pairs(s):
        return sorted((p-q)%n for p in s for q in s)
    assert pairs(x)==pairs(y)
    return x,y


def histogram(n,p,k):
    # Collect every nonempty tuple by moving a cursor backwards through the bits.
    bits = sum(1<<j for j in p)*((1<<n)+1)
    mask = (1<<k)-1
    starts = {(x-j)%n for x in p for j in range(k)}
    words = Counter((bits>>j)&mask for j in starts)
    words[0] = n-len(starts)
    return words


def catalog():
    totals = Counter()
    for steps in combinations(range(433,465),3):
        n = sum(steps)
        x,y = geometry(steps)
        assert histogram(n,x,10)==histogram(n,y,10)
        a,b = (histogram(n,z,11) for z in (x,y))
        assert a[1+128+1024]==b[1+8+1024]==3 and a[1+8+1024]==b[1+128+1024]==0
        totals[n] += 1
    assert sum(totals.values())==4960 and set(totals)==set(range(1302,1390))
    return totals


def measure(u,b,q):
    # Rebuild H from the midpoint gradient and adjacent-layer velocity.
    V = P = G = turns = A = X = T = 0
    floor,scale = 10*S*S,1
    for j,((x,y),(r,s)) in enumerate(zip(u,b,strict=True)):
        w,z = u[j-1]
        l,k = b[j-1]
        norm = x*x+y*y
        ds = (x-r)**2+(y-s)**2
        G += ((x+r)-(w+l))**2+((y+s)-(z+k))**2-((x-r)-(w-l))**2-((y-s)-(z-k))**2
        V += ds
        P += (S*S-x*r-y*s)**2+(x*s-y*r)**2
        A,T = max(A,norm,r*r+s*s),max(T,ds)
        dist = (x-w)**2+(y-z)**2
        X = max(X,dist,(r-l)**2+(s-k)**2)
        area = w*y-z*x
        turns += int(w>=0>x and area>0)-int(w<0<=x and area<0)
        edge = min(norm,w*w+z*z)
        p,t = (area*area,dist) if w*x+z*y<edge else (edge,1)
        if p*scale<floor*t:
            floor,scale = p,t
    h,d = F(1,q),F(2,5*q)
    H = h*((2-d*d)*V/(d*d)+F(P,S*S))/(4*S*S)+F(q*G,8*S*S)
    e = F(1,S)
    A,T,X = (audit.up(F(x,S*S)) for x in (A,T,X))
    error = len(u)*h*(((T+2*e)**2-T*T)/(2*d*d)+((X+2*e)**2-X*X)/(2*h*h)
                      +((1+(A+e)**2)**2-(1+A*A)**2)/4)
    return turns,audit.down(F(floor,scale*S*S))-e,H,error


def layer(states,index,side):
    row = next(states)
    assert (int(row["block"]),row["side"])==(index,side)
    return list(zip(map(int,row["real"].split()),map(int,row["imag"].split()),strict=True))


def certification(i,row,states,families,totals):
    q = int(row["q"])
    b,u = (layer(states,i,k) for k in ("previous","current"))
    uniform = True
    for x in (b,u):
        assert len(x)==1732*q
        uniform &= len(set(x[-32*q:]+x[:32*q]))==1
    assert uniform==bool(int(row["uniform"]))
    w,minimum,H,error = measure(u,b,q)
    _,_,slot,_ = measure(u[:4*q],b[:4*q],q)
    assert w==int(row["winding"])
    for key,val in zip(("chord","H","slot_H","H_error"),(minimum,H,slot,error)):
        near(row[key],val)
    assert abs(H-F(row["half"]))<=error+F(1,10**9)
    ok = uniform and w==int(row["turns"]) and minimum>0 and int(row["resolved"])
    assert int(row["box_ok"])==ok
    # Compute the two-layer energies directly on both orientations at three lengths.
    for gaps in ((433,434,435),BASE,(462,463,464)):
        n = sum(gaps)
        for sign in (1,-1):
            def full(x):
                z = x[::sign]
                return sum((z+[z[-1]]*((g-433)*4*q) for g in gaps),[])
            got = measure(full(u),full(b),q)
            assert got==(sign*3*w,minimum,3*H+(n-1299)*slot,n*error/433)
    result = Counter()
    for n in sorted(totals):
        z = next(families)
        assert tuple(map(int,(z["block"],z["extra"],z["n"],z["copies"],z["turns"])))==(
            i,n-1299,n,totals[n],3*w)
        upper = 3*H+(n-1299)*slot+n*error/433
        direct,mid = audit.audit(z,n*4,F(1,q),F(2,5*q),F(row["gamma"]),3*w,upper,minimum)
        verified = bool(ok and w==1 and (direct or mid))
        assert verified==bool(int(z["verified"]))
        for name,value in (("direct",direct),("midpoint",mid),("verified",verified)):
            result[name] += int(value)*totals[n]
    return result


def cases():
    table = []
    def pair(i,kind,g=0,stop=320):
        table.extend((i,kind,g,s,stop) for s in "XY")
    for i in range(12):
        if i not in (5,8,11):
            pair(i,"recover")
        if i in (0,1,2,4,7,10):
            pair(i,"continue",stop=960)
    for g in list(range(17,33))+[34,36,40,48,56,64,80,96,120,160,216,300,416,417,432,433]:
        pair(0,"compress",g)
        pair(1,"compress",g)
        if g in (17,23,27,31):
            pair(2,"compress",g)
    for i in range(3):
        pair(i,"center")
    assert len(table)==172
    return table


def history(row,log,source,gaps):
    q = int(source["q"])
    d = F(2,5*q)
    duration = int(row.get("stop",320))
    end = int(duration/d)
    gamma = F(source["gamma"])
    n = sum(gaps)
    assert int(row["n"])==n
    # Per-slot first and second moments suffice for the launch checks.
    pulse = [t**3*(6*t*t-15*t+10) for t in [(j+.5)/(2*q) for j in range(2*q)]]
    mean,moment = sum(pulse)/len(pulse),sum(t*t for t in pulse)/len(pulse)
    p = 4*len(gaps)/n
    mu = (p if row.get("kind")=="center" else 3/40)*mean
    gain = float(source["strength"])/sqrt(.075*moment-(.075*mean)**2)
    energy = 2*n*gain**2*(p*moment-2*p*mean*mu+mu*mu)
    charge = 4*n*gain*float(1+d*gamma/2)*abs(p*mean-mu)
    for name,v in (("mean",mu),("gain",gain),("energy0",energy),("charge0",charge),
                   ("half0",energy*float(1+d*gamma/2)**2)):
        near(row[name],v)
    drift = float(row["half"])+float(row["work"])-float(row["defect"])-float(row["half0"])
    assert float(row["work"])>=0 and abs(drift)<=float(row["error"])+1e-8
    t,plus,minus,other_plus,other_minus = np.array(log["events"].split(),int).reshape(-1,5).T
    assert len(t)<=int(row["count"]) and int(t.max(initial=0))==int(row["last_tick"])
    assert np.all(np.diff(t)>0) and np.all((t>0)&(t<=end))
    assert all(np.all(x>=0) for x in (plus,minus,other_plus,other_minus))
    moves = plus-minus
    assert np.array_equal(moves,other_plus-other_minus)
    changes = np.zeros(end+1,int)
    changes[t] = moves
    assert moves.sum()==int(row["turns"])
    resolved = (int(row["angle"])==int(row["turns"]) and int(row["bad"])==int(row["mismatch"])==0
                and float(row["error"])<1e-6 and abs(float(row["max_charge"])-float(row["charge0"]))<1e-6)
    assert int(row["resolved"])==resolved
    return changes.cumsum()


def verify(details=False):
    csv.field_size_limit(8_000_000)
    totals = catalog()
    logs,states,families = data("changes"),data("states"),data("families")
    def log(kind,i):
        x = next(logs)
        assert (x["kind"],int(x["id"]))==(kind,i)
        return x
    blocks = list(data("blocks"))
    assert len(blocks)==12
    traces,certs = [],[]
    for i,r in enumerate(blocks):
        q = (8,16,32)[i%3]
        assert tuple(int(r[x]) for x in ("block","setting","q"))==(i,i//3,q)
        assert (F(r["h"]),F(r["d"]))==(F(1,q),F(2,5*q))
        assert F(r["strength"])==F(120+2*(i//3%2),100)
        assert F(r["gamma"])==F(60+4*(i//6),1000)
        assert int(r["first027"]) in {-1,*range(0,321,5)}
        traces.append(history(r,log("block",i),r,(433,)))
        certs.append(certification(i,r,states,families,totals))
        if details:
            print("Block",i,"W",r["turns"],"H",r["H"],"t(.27)",r["first027"],dict(certs[-1]))
    trials = list(data("trials"))
    results = defaultdict(list)
    recovery = {}
    for j,(r,case) in enumerate(zip(trials,cases(),strict=True)):
        i,kind,g,side,stop = case
        assert (int(r["id"]),int(r["block"]),r["kind"],int(r["g"]),r["side"],int(r["stop"]))==(
            j,i,kind,g,side,stop)
        gaps = (g,g+1,1343-2*g) if g else BASE
        assert tuple(int(r["gap"+str(a)]) for a in (1,2,3))==gaps
        for x,standard in zip(geometry(gaps),geometry(BASE)):
            for k in (7,11):
                if min(gaps)>15+k:
                    assert histogram(1344,x,k)==histogram(1344,standard,k)
        assert 0<=float(r["power"])<1e-11
        series = history(r,log("trial",j),blocks[i],gaps)
        ref = traces[i] * (3 if side=="X" else -3)
        assert int(r["forecast"])==ref[-1]
        d = F(blocks[i]["d"])
        t = 0 if kind=="center" else int(min(320,F(4,5)*(min(gaps)-17))/d)
        assert int(r["guarantee"])==t and int(r["hold"])==series[t]
        diff = series[:len(ref)]-ref
        first = int(np.argmax(diff!=0)) if np.any(diff) else -1
        assert (int(r["first_tick"]),int(r["delta"]))==(first,int(diff[first]) if first>=0 else 0)
        assert not np.any(diff[:t+1]),(j,t,first)
        if kind=="recover":
            assert int(r["same_current"])==int(r["same_previous"])==1
            recovery[i,side] = series
        else:
            assert int(r["same_current"])==int(r["same_previous"])==-1
        if kind=="continue":
            assert np.array_equal(series[:len(ref)],recovery[i,side])
        results[kind,g,i//3].append((r,d))
    for rows in (logs,states,families):
        assert next(rows,None) is None
    summary = []
    for key,group in results.items():
        def column(k):
            values = [int(r[k]) for r,_ in group]
            return list(zip(values[::2],values[1::2]))
        endpoints = column("turns")
        stable = len(set(endpoints))==1 and all(int(r["resolved"]) and int(r["last_tick"])*d<=120
                       and float(r["late_edge"])>=.7 for r,d in group)
        hits = stable and column("forecast")==endpoints
        hold = stable and column("hold")==endpoints
        first = min((int(r["first_tick"])*d for r,d in group if int(r["first_tick"])>=0),default=-1)
        summary.append((key,stable,hits,hold,endpoints,float(first)))
        if details:
            print(key,endpoints,"stable",stable,"hit",hits,"hold",hold,"first",float(first))
    print("117  Checked 4,960 geometries, 12 isolated boxes and 172 direct tests.",
          sum(r["verified"]==4960 for r in certs),"/ 12 block predictions certified on every arrangement.")
    return blocks,certs,trials,summary


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    verify("--details" in sys.argv)
