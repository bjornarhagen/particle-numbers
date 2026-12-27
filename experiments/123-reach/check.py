"""Independent checks of the weighted growth factors and integer winding comparisons."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
H,T,G = F(".0625"),F(".025"),F(".06")
Q = 1<<40
S = Q*Q
MARKS = {
    119:[(0,1,6,10,12,19),(0,6,7,12,16,25),(0,2,5,12,20,23),(0,2,5,9,12,21)],
    121:[(0,1,3,9,12,22),(0,1,3,13,19,22),(0,2,4,9,12,18),(0,2,4,9,18,21)],
}


def rows(name,study=None):
    path = HERE/(name+".csv")
    if study:
        path = HERE.parent/("119-launch" if study==119 else "121-decks")/(name+".csv")
        if not path.is_file():
            path = HERE/(name+str(study)+".csv")
    with path.open() as f:
        yield from csv.DictReader(f)


def geometry(study,label,k):
    def hist(i,w):
        marks = MARKS[study][i%4]
        bit = sum(2**(x if i<4 else 26-x) for x in marks)
        return Counter((bit*(2**27+1)>>s)%(2**w) for s in range(27))
    left,right = {"AB":((0,),(1,)), "CD":((2,),(3,)),
                  "both":((0,3),(1,2)) if study==119 else ((0,6),(1,7))}[label]
    def equal(w):
        def combined(side):
            return sum((hist(i,w) for i in side),Counter())
        return combined(left)==combined(right)
    assert equal(k) and not equal(k+1)
    # Verify nearest window indexing and that every offset uses every start once.
    starts = Counter()
    for j in range(3456):
        s = (j+1-64*k+64)//128
        a,b = j+1-s*128,(s+k)*128-j-1
        assert a+b==128*k and min(a,b)>=64*(k-1)
        starts[a-64*k,s%27] += 1
    assert starts==Counter((t,i) for t in range(-64,64) for i in range(27))
    return {i%4:(1 if i in left else -1)*(1 if i<4 else -1) for i in left+right}


def upstream(study):
    cases = {r["case"]:r for r in rows("trials",study)}
    assert set(cases)==set("ABCD")
    histories = {c:[] for c in cases}
    events = {c:Counter() for c in cases}
    for r in rows("envelope",study):
        c = r["case"]
        assert int(r["tick"])==len(histories[c]) and int(r["safe_bits"])>=80
        assert r["bits"]==cases[c]["bits"]
        cap,chord = int(r["cap"]),int(r["next_chord_units"])
        assert 0<cap<256*65536 and 0<=chord<2**32
        histories[c].append((cap,chord))
    for r in rows("patches",study):
        c = r["case"]
        assert r["bits"]==cases[c]["bits"] and int(r["unresolved"])==0
        tick = int(r["tick"])
        assert 1<=tick<=6000
        events[c][tick] += int(r["positive"])-int(r["negative"])
    for c,r in cases.items():
        assert int(r["certified"]) and int(r["safe_bits"])>=80 and int(r["unresolved"])==0
        assert int(r["winding"])==sum(events[c].values())
        assert len(histories[c])==int(r["ticks"])==6000
        assert int(r["peak_cap"])==max(v[0] for v in histories[c])
    return histories,events


def prefix_data(study,label,k,source):
    histories,events = source
    signs = geometry(study,label,k)
    selected = {"ABCD"[i]:s for i,s in signs.items()}
    result = [(0,Q,0)]
    for t in range(1,6001):
        # Until the first jump the cumulative difference is zero.
        change = sum(s*events[c][t] for c,s in selected.items())
        caps,chords = zip(*(histories[c][t-1] for c in selected))
        result.append((max(caps),min(chords),change))
        if change:
            return result
    raise AssertionError("Expected a contrast")


def sqrt_up(x):
    a,b = x.numerator,x.denominator
    n = isqrt(a*b*S*S)//b
    v = n+int(n*n*b<a*S*S)
    assert (v-1)**2*b<a*S*S<=v*v*b
    return v


@lru_cache(None)
def polynomial(r):
    # Coefficients of A(I-d²A/4), in increasing powers of the nonnegative Laplacian.
    u = (r-1)**2/r
    c = 1+u/2
    lam = 1+u/H**2
    w = (lam-1)*(1+c)/2
    p = lam-lam*lam*T*T/4
    a = c-c*lam*T*T/2
    b = -(c*T)**2/4
    assert w==((r-1/r)/(2*H))**2
    ok = p>0 and a+4*b/H**2>=0 and a*lam**2>=p*w and b*lam**2+p*w*H**2/4>=0
    return c,lam,p,a,b,w,ok


@lru_cache(80000)
def ratios(r,cap):
    _,lam,p,a,b,w,ok = polynomial(r)
    assert ok
    J = F(cap*3,2**16)
    triangle = ((2*lam+J)*T)**2/(4*p)
    choose = triangle
    if J<4*lam:
        corrected = w/(1-J/(4*lam))
        value = max(lam*lam/p,corrected/a)
        if b*value+corrected*H**2/4>=0:
            assert value*p>=lam*lam and value*a>=corrected
            choose = min(choose,T*T*value)
    return sqrt_up(choose),sqrt_up(triangle),choose*p==(T*lam)**2


@lru_cache(None)
def angle_tests(r,k,n):
    f = []
    for i in range(128):
        z = F(2*i+1,256)
        t = 1-abs(1-2*z)
        f.append(6*t**5-15*t**4+10*t**3)
    mean = sum(f)/576
    variance = (sum((x-mean)**2 for x in f)+448*mean**2)/576
    factor = ((1+G*T/2)*F(11,5))**2/(variance*polynomial(r)[2])
    each = 0
    for x in f[::-1]:
        each = x*x+each/r**2
    pulse = each/(1-r**-256)
    complete = (r+1)*(r**128-1)*r**(-64*(k+1))/(r-1)
    worst = 256*r**(-64*(k-1))
    assert complete<=worst
    return tuple(v*factor*(u*n)**2 for u,v in ((complete,pulse),(complete,1/(1-r**-2)),(worst,pulse)))


def step(P,rho):
    if P is None or rho>=S:
        return None
    q,b = divmod(2*P*rho,S-rho)
    return P+q+int(b>0)


def apply(bound,P,m):
    return P is not None and P*bound.numerator<4*m*m*bound.denominator


def audit_test(r,study,label,k,trace,tests,details):
    total = weak = S
    stencil = 64*(k-1)
    first = len(trace)-1
    assert first>stencil
    angles = angle_tests(r,k,54 if label=="both" else 27)
    flags = []
    sharp = 0
    for i,(cap,units,jump) in enumerate(trace):
        rho = other = 0
        if i:
            rho,other,fixed = ratios(r,cap)
            sharp += int(fixed)
            total,weak = step(total,rho),step(weak,other)
        yes = [apply(angles[0],total,units),apply(angles[0],weak,units),
               apply(angles[1],total,units),apply(angles[2],total,units)]
        assert not any(yes[1:]) or yes[0]
        if jump:
            assert not any(yes)
        flags.append([ok or i<=stencil for ok in yes])
        if r==F(5,3):
            row = next(details)
            assert row["label"]==label
            for tag,val in (("study",study),("k",k),("tick",i),("contrast",jump),("cap",cap),
                            ("chord_units",units),("rho",rho),("triangle_rho",other),("energy",total),
                            ("triangle_energy",weak),*zip(("passed","triangle","flat","worst"),yes)):
                assert row[tag]==("" if val is None else str(int(val))),(tag,i)
    valid = list(zip(*flags))
    prefix,a,b,c = [x.index(False)-1 for x in valid]
    last = max(i for i,z in enumerate(valid[0]) if z)
    target = prefix>=stencil*F(7,4) and prefix>=first*F(3,5)
    prior = {6:967,7:1157,8:1373,9:1591}[k]
    row = next(tests)
    assert row["label"]==label and F(row["ratio"])==r
    cols = ("study k stencil first previous jump valid triangle_valid constant_steps prefix last "
            "triangle flat worst target").split()
    expected = (study,k,stencil,first,prior,jump,int(total is not None),int(weak is not None),sharp,
                prefix,last,a,b,c,int(target))
    assert tuple(int(row[x]) for x in cols)==expected
    return tuple((prefix,last,a,b,c,sharp,target))


def controls():
    # Compute the raw update with integer coefficients, then measure E via centered gradients.
    indices = range(-2,66)
    x = defaultdict(F,{j:F(1,2**(20+j)) for j in range(64)})
    old = defaultdict(F,{j:x[j]*F(29,40) for j in indices})
    new = {j:((13445-5*x[j]**2)*x[j]+1280*(x[j+1]+x[j-1])-7994*old[j])/8006 for j in indices}
    b,u,v = [defaultdict(F,{j:t[j]*F(2)**j for j in indices}) for t in (old,x,new)]
    demo = iter(rows("controls"))
    for tag,r in (("weighted",F(2)),("omitted",F(1)),("excluded",F(8))):
        row = next(demo)
        chi,lam,p,_,_,_,ok = polynomial(r)
        assert tag==row["test"] and F(row["weight"])==(8 if tag=="excluded" else 2)
        assert (chi,lam,p,ok)==(F(row["chi"]),F(row["lambda"]),F(row["p"]),int(row["coefficient_ok"]))
        if tag=="excluded":
            assert not ok and row["inequality"]==""
            continue
        def energy(y,z):
            return H*sum(((z[j]-y[j])/T)**2+lam*y[j]*z[j]+
                         chi*(y[j+1]-y[j])*(z[j+1]-z[j])/H**2 for j in indices)/2
        E,E2 = energy(b,u),energy(u,v)
        assert (E,E2,E2-E,E2+E)==tuple(F(row[k]) for k in ("before","after","difference","total"))
        if tag=="weighted":
            rho = ratios(r,65536)[0]
            rhs = 0
            norm = 0
            for j in indices:
                dz = (v[j]-b[j])/2
                z = dz/T
                Y = (2*lam-x[j]**2)*u[j]+(r-1/r)*(u[j-1]-u[j+1])/(2*H**2)
                rhs += H*dz*(Y-G*z)
                Au = lam*u[j]+chi*(2*u[j]-u[j-1]-u[j+1])/H**2
                accel = (v[j]+b[j]-2*u[j])/T
                norm += H*(z*z+u[j]*Au+(accel**2+2*T*accel*Au)/4)
            assert rhs==E2-E and norm==E2+E
        else:
            rho = sqrt_up(T*T*25/(4*p))
        assert rho==int(row["rho"])
        assert ((E2-E)*S<=rho*(E2+E))==bool(int(row["inequality"]))==(tag=="weighted")
    assert next(demo,None) is None


def verify(detail=False):
    controls()
    details,tests = iter(rows("bounds")),iter(rows("tests"))
    weights = [F(a,b) for a,b in ((9,8),(5,4),(4,3),(3,2),(5,3),(2,1),(9,4),(5,2),(3,1),(4,1),(5,1))]
    wins = 0
    for study,k0 in ((119,6),(121,8)):
        source = upstream(study)
        for label in ("AB","CD","both"):
            k = k0+int(label=="both")
            trace = prefix_data(study,label,k,source)
            scores = {r:audit_test(r,study,label,k,trace,tests,details) for r in weights}
            primary = scores[F(5,3)]
            wins += int(primary[-1])
            if detail:
                best = max(weights,key=lambda r:scores[r][0])
                print(study,label,"first",len(trace)-1,"primary",primary,"best",best,scores[best])
    assert next(details,None) is None and next(tests,None) is None
    print("123  Checked six comparisons at eleven spatial weights.",wins,"of 6 primary targets met.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify("--details" in sys.argv)
