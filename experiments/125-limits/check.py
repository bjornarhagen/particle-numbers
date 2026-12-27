"""Rebuild the convergence tests and the interval proof without importing the driver."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
PI = Q(3141592653589793,10**15)
HIGH = PI+Q(1,10**15)


def rows(name,previous=None):
    f = HERE/(name+".csv")
    if previous:
        f = HERE.parent/previous/(name+".csv")
        if not f.exists():
            f = HERE/(name+previous[:3]+".csv")
    with f.open() as stream:
        yield from csv.DictReader(stream)


def check_pi():
    # Machin's formula. tan(4 atan(1/5)) = 120/119. Subtracting atan(1/239)
    # gives tangent 1 in the first quadrant. Bound both series by alternating sums.
    def atan(q):
        s = sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(20))
        return s,s+Q(1,41*q**41)
    a,b = atan(5)
    c,d = atan(239)
    assert PI<16*a-4*d<16*b-4*c<HIGH


def sqrt(x):
    n = isqrt(x.numerator*x.denominator*10**32)//x.denominator
    t = Q(n,10**16)
    u = t+Q(int(t*t<x),10**16)
    assert t*t<=x<=u*u
    return t,u


@lru_cache(None)
def barrier(L,m):
    nu = max(0,2*m-1)*PI/L
    R2 = 1-nu**2
    small = 2*nu**2
    lo,hi = small,R2
    if lo>=hi:
        return Q(0),R2,*sqrt(small),Q(0)
    for _ in range(40):
        t = lo+(hi-lo)/2
        rad = t-small
        arc = sqrt(2*rad)[0]*(3*R2*(2*t-rad)-t*rad)/(3*t)
        branch = arc+L*nu**2*(2-nu**2)/4
        flat = (1-t)**2*L/4
        if branch<=flat:
            lo = t
        else:
            hi = t
    return min(branch,flat),R2,*sqrt(small),sqrt(t)[0]


def cases():
    for trial in rows("trials","115-protect"):
        yield "115",trial["id"],int(trial["L"]),Q(trial["h"]),Q(trial["d"]),int(trial["box_winding"]),trial
    for prev in ("119-launch","121-decks","120-exact"):
        for trial in rows("trials",prev):
            n = int(trial.get("n",54))
            h = Q(1,int(trial.get("q",16)))
            yield prev[:3],trial["case"],4*n,h,2*h/5,int(trial["winding"]),trial
    for r in rows("classes","120-exact"):
        h = Q(1,16 if r["family"]=="fine" else 8)
        yield ("120-"+r["family"],r["n"]+"/"+r["turns"],4*int(r["n"]),h,
               2*h/5,int(r["turns"]),r)


def sources():
    points = {(r["id"],r["time"]):r for r in rows("checkpoints","115-protect")}
    parts = {}
    for study,key,L,h,d,m,source in cases():
        if study=="115":
            r = points[key,source["chosen"]]
            H = Q(r["half"])+Q(1,10000)
            assert m==int(r["winding"])
            certified = int(source["verified"])
        else:
            r = source
            certified = int(r["certified"])
            if study in ("119","120","121"):
                H = Q(r["energy"])+Q(r["error"])
                if study=="120":
                    parts[key] = H,Q(r["slot_energy"])+Q(r["slot_error"]),L//4
            elif study=="120-close":
                x,y,n = parts["close"]
                H = x+(L//4-n)*y
            elif study=="120-compound":
                x,y,n = parts["B"]
                u,v,p = parts["T"]
                assert y==v
                H = 3*(x+u)+(L//4-3*n-3*p)*v
            else:
                labels = {"120-fine":["fine"],"120-base":["B"],"120-mixed":"BTUVZ"}[study]
                assert len({parts[k][1:] for k in labels})==1
                H = max(3*parts[k][0]+(L//4-3*parts[k][2])*parts[k][1] for k in labels)
        assert abs(Q(r["H"])-H)<Q(1,10**12)
        assert not certified or (int(r["induction"]) and (int(r["midpoint"]) or int(r["direct"])))
        yield study,key,L,h,d,m,H,certified


def check_case(record,params):
    study,key,L,h,d,w,H,certified = params
    m = abs(w)
    assert (study,key)==(record["study"],record["id"])
    assert 0<h<=1 and (L/h).denominator==1 and h*2*m<L
    a2 = 2-2*(d/h)**2-d*d
    assert a2>0 and d>0
    J = 26*H/25
    Z = J*d**2/(a2*h)
    M = sqrt(1+Z+2*sqrt(J/h)[1])[1]+sqrt(4*Z)[1]/2
    divisor = a2-(M**2-1)*d*d
    limit = min(J,(a2+d*d)*H/divisor) if divisor>0 else J
    E = (6+h*h)*limit/6
    barrier0,p,lower,r,R = barrier(L,m)
    twolo,twohi = sqrt(Q(2))
    upper = lower+(barrier0-E-Q(1,10**8))/(twohi*p) if p>0 else Q(0)
    s = Q(max(0,floor(min(R,upper,Q(4,5))*10**6)),10**6)
    if s>r:
        assert E+twohi*p*(s-lower)+Q(1,10**8)<=barrier0
    K = m*2*HIGH/L
    acute = s>r and s*s*twolo>h*K
    def gap(x):
        return x**2*(1-x)*(4-h*h+h*h*x)/4-K*K
    first = acute and gap(s*s)>0
    candidates = [Q(1,k) for k in (2,4,8,16) if gap(Q(1,k))>0]
    U = min(candidates,default=None)
    D0 = limit*(1+L*h*sqrt(2*h*limit)[1]/2)/L
    diff = None
    if U and s:
        diff = ((1-U)**2*s**6-4*D0*s**6-2*K*K*(s**4+(h*K)**2))/(4*s**6)
    second = acute and diff is not None and diff>0
    stability = 1-3*K*K-h*h*K*K*(1-K*K)/2
    passes = bool(certified and K<1 and stability>0 and ((m==0 and E<barrier0) or first or second))
    # sin(x) >= x-x^3/6 at x=h*pi*m/L. Evaluate at the lower pi bound,
    # using monotonicity of sin on [0,pi/2] and the half-turn restriction.
    x = h*PI*m/L
    sq = 1-((2*x-x**3/3)/h)**2
    vals = (L,h,d,w,H,certified,limit,E,barrier0,r,R,s,K,gap(s*s),int(acute),int(first),
            U,D0,diff,int(second),stability,int(passes),1-K*K,sq)
    names = ("L h d winding H protected J0 kappa barrier r R s K g_margin acute extremum "
             "U D0 second_margin second transverse converges radial_lower radial_upper")
    for k,y in zip(names.split(),vals,strict=True):
        want = "" if y is None else str(float(y)) if isinstance(y,Q) else str(y)
        assert record[k]==want,(study,key,k,record[k],want)
    return certified,passes,m==0,first,second


# Exact rational interval endpoints, rounded out to the 32-place grid only
# after each product, with an explicitly differentiated shooting recurrence.
SCALE = 10**32


def pair(v):
    return Q(v),Q(v)


def add(*args):
    return tuple(map(sum,zip(*args)))


def sub(a,b):
    return a[0]-b[1],a[1]-b[0]


def mult(a,b):
    p = [x*y for x in a for y in b]
    return Q(floor(min(p)*SCALE),SCALE),Q(ceil(max(p)*SCALE),SCALE)


def size(x):
    return max(map(abs,x))


def solve(radius):
    a,b = [add(pair(z),(-radius,radius)) for z in ("0.31871118605925614","0.6130570663144829")]
    one,zero,half = pair(1),pair(0),pair("0.5")
    c = add(one,mult(a,a))
    xy = [(a,zero),(mult(mult(c,a),half),b)]
    da = [(one,zero),(mult(add(c,mult(add(a,a),a)),half),zero)]
    db = [(zero,zero),(zero,one)]
    for j in range(1,10):
        x,y = xy[j]
        c = add(one,mult(x,x),mult(y,y))
        for line in (da,db):
            dx,dy = line[j]
            dc = add(mult(x,dx),mult(x,dx),mult(y,dy),mult(y,dy))
            line.append(tuple(sub(add(mult(c,v),mult(dc,w)),u)
                              for u,v,w in zip(line[j-1],line[j],xy[j])))
        xy.append(tuple(sub(mult(c,v),u) for u,v in zip(xy[j-1],xy[j])))
    def residual(path):
        return path[9][1],sub(path[10][0],path[8][0])
    return xy[:10],residual(xy),residual(da),residual(db)


def controls():
    readings = {(r["test"],r["quantity"]):(Q(r["lower"]),Q(r["upper"])) for r in rows("controls")}
    assert len(readings)==10
    r,s = Q(1,5),Q(4,5)
    for x,y in ((r,s),(s,r)):
        assert (2*x+y)*4==25*x*(1-x*x)
    area2 = r*r*s*s*3/4
    assert readings.pop(("alternating","min_chord_squared"))==pair(area2/(r*r+s*s+r*s))
    assert readings.pop(("alternating","turns"))==pair(2)
    # For x=cos(kj), y=-2sin(kj), k=pi/4, mean squared differences
    # sum to 5(1-cos k), amplitude term equals rho^2 and cross term is -2.
    bound = readings.pop(("unstable","quadratic_per_length_upper"))
    assert bound[0]==bound[1]==(7*sqrt(Q(2))[1]-11)/2<0
    assert 1+Q(3,50)*Q(1,40)/2>0
    domain = Q(1,10**12)
    path,_,i,j = solve(domain)
    _,center,_,_ = solve(Q(0))
    A = [tuple(pair(x) for x in row.split()) for row in (
        "-.21661426726533559 -.024660994148996248",".03265306587211342 .0036796939830878936")]
    determinant = sub(mult(A[0][0],A[1][1]),mult(A[0][1],A[1][0]))
    assert determinant==readings.pop(("shoot","det")) and determinant[0]>0
    for n,coefficients in enumerate(A):
        def apply(v):
            return add(*(mult(x,y) for x,y in zip(coefficients,v)))
        step = apply(center)
        rate = sum(size(sub(pair(int(n==m)),apply(v))) for m,v in enumerate((i,j)))
        assert rate<=Q(1,2) and size(step)<=domain/2
        assert readings.pop(("shoot",f"contraction{n}"))==pair(rate)
        assert readings.pop(("shoot",f"correction{n}"))==step
    energy = pair(0)
    for k,(r,(x,y)) in enumerate(zip(rows("shooting"),path,strict=True)):
        norm = add(mult(x,x),mult(y,y))
        assert tuple(map(int,r.values()))==(k,*(v*SCALE for v in (*x,*y,*norm)))
        if k not in (0,9):
            assert y[0]>0
        if k==0:
            initial = norm
            assert x[0]>0
        if k==9:
            assert x[1]<0 and initial[1]<norm[0]
        if k:
            u,v = path[k-1]
            assert add(mult(x,u),mult(y,v))[0]>0
            for z in (sub(x,u),sub(y,v)):
                energy = add(energy,mult(z,z))
        z = sub(norm,pair(1))
        energy = add(energy,mult(mult(z,z),pair(Q(1,4 if k in (0,9) else 2))))
    assert energy==readings.pop(("shoot","nodal_energy"))
    B = barrier(18,1)[0]
    assert readings.pop(("shoot","barrier"))==pair(B) and energy[0]>B
    assert not readings


def verify(details=False):
    check_pi()
    controls()
    counts = defaultdict(Counter)
    for r,v in zip(rows("tests"),sources(),strict=True):
        old,new,zero,one,two = check_case(r,v)
        count = counts[v[0]]
        count["total"] += 1
        count["protected"] += old
        count["converges"] += new
        count["zero"] += int(new and zero)
        count["extremum"] += int(new and not zero and one)
        count["second_only"] += int(new and not zero and not one and two)
        if details and not new:
            print("inconclusive",*v[:2])
    assert counts["115"]["total"]==58
    assert all(counts[x]["total"]==4 for x in ("119","121"))
    if details:
        for family,c in counts.items():
            print(family,dict(c))
    return counts


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    results = verify("--details" in sys.argv)
    print("125 verified",sum(c["total"] for c in results.values()),"decisions and three controls")
