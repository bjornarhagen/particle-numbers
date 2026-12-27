"""273 replay by Fourier expansion at 41 parameter values."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
METRIC = [1,4,6,4,1]
PHASE = [1,32,32**2,32**3,0]
GAMMA = PHASE[0]-2*PHASE[2]
PHYSICAL = [1,4,6,4,2]
PILOT = [1,1,1,1,2]
KEYS = ["unit","moment","F0","F1","F2","F3","pilot_unit","pilot_moment"]


def matrix(t):
    columns=[]
    for j in range(5):
        col=[1]
        for x,y in [(1,t)]*(4-j)+[(-t,1)]*j:
            col=[x*a+y*b for a,b in zip(col+[0],[0]+col)]
        columns.append(col)
    return list(zip(*columns))


def jacobian(mat,amp):
    # Base-32 coordinates for the first four phase exponents.
    # In each coordinate all differences to test are <32.
    current = {0:{0:1}}
    for row in mat[:4]:
        values = [a*b for a,b in zip(row,amp)]
        nxt = {}
        for used,poly in current.items():
            # Expand one determinant row, dividing its derivative by i.
            for j,z in enumerate(values[:4]):
                if (used>>j)&1 or not z:
                    continue
                dst = nxt.setdefault(used|(1<<j),defaultdict(int))
                parity = (used>>(j+1)).bit_count() % 2
                for i,w in enumerate(values):
                    if j==i or not w:
                        continue
                    d=PHASE[j]-PHASE[i]
                    c=z*w*(-1 if parity else 1)
                    for e,v in poly.items():
                        dst[e+d] += v*c
                        dst[e-d] -= v*c
        current = {m:{k:v for k,v in p.items() if v} for m,p in nxt.items()}
    return current.get(15,{})

def weights(t):
    R = matrix(t)
    norm = [12//c for c in METRIC]
    B = [1,4,6,4,4]
    assert sum(B) == 19 and [F(u*u,c) for u,c in zip(PHYSICAL,METRIC)]==B
    assert 4*(5-4)<9<4*(5+4)
    for j in range(5):
        for k in range(5):
            parts = [h*r[j]*r[k] for r,h in zip(R,norm)]
            assert sum(parts)==(norm[j]*(1+t*t)**4 if j==k else 0)
            dipole = sum((2-i)*x for i,x in enumerate(parts))
            z = B[j]*(2-j) if j==k else 0
            x = [4,12,12,8][min(j,k)] if abs(j-k)==1 else 0
            expected = 12*(1+t*t)**3*((1-t*t)*z-t*x)
            assert dipole*PHYSICAL[j]*PHYSICAL[k]==expected
            if t and (j,k)==(0,1):
                assert dipole*PILOT[j]*PILOT[k]!=expected
    g={s*(PHASE[k]-PHASE[k+1]):v for s in [-1,1]
       for k,v in enumerate([4,12,12,8])}
    fields = [{0:1},g]
    for row in R[:4]:
        values = [x*y for x,y in zip(row,PHYSICAL)]
        fields.append({PHASE[i]-PHASE[j]:v*w for i,v in enumerate(values)
                       for j,w in enumerate(values) if i!=j})
    out=[]
    for amp,W in ((PHYSICAL,fields),(PILOT,fields[:2])):
        p=jacobian(R,amp)
        for f in W:
            def coef(m):
                return sum(v*p.get(m*GAMMA-k,0) for k,v in f.items())
            if amp is PHYSICAL or f is not g:
                assert coef(0)==0
            assert coef(2)==coef(-2)==0
            assert coef(1)==coef(-1)
            out.append(coef(1))
    return out


def trim(x):
    while x and x[-1]==0:
        x.pop()
    return x

def interpolate(values):
    coeff=[F(0)]*len(values)
    basis=[F(1)]
    for i in range(len(coeff)):
        for j,x in enumerate(basis):
            coeff[j]+=values[0]*x
        basis=[(u-i*v)/(i+1) for u,v in zip([0]+basis,basis+[0])]
        values=[b-a for a,b in zip(values,values[1:])]
    return trim(coeff)


def divide(a,b):
    a=a[:]
    q=[F(0)]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b)
        q[k]=a[-1]/b[-1]
        for j,x in enumerate(b):
            a[j+k]-=x*q[k]
        trim(a)
    return q,a


def common(a,b):
    while b:
        a,b=b,divide(a,b)[1]
    return [x/a[-1] for x in a]


def derivative(a):
    return [j*a[j] for j in range(1,len(a))]


def clean(a):
    assert a
    if sum(a)==0:
        return False
    while a[0]==0:
        a=a[1:]
    squarefree,rem=divide(a,common(a,derivative(a)))
    assert not rem
    prev,cur=squarefree,derivative(squarefree)
    left,right=[],[]
    while prev:
        if prev[0]:
            left.append(prev[0]>0)
        if sum(prev):
            right.append(sum(prev)>0)
        if not cur:
            break
        rem=divide(prev,cur)[1]
        prev,cur=cur,[-u for u in rem]
    def changes(seq):
        return sum(a!=b for a,b in zip(seq,seq[1:]))
    return changes(left)==changes(right)


def verify(details):
    def records(name,field):
        with (HERE/(name+".csv")).open(newline="") as f:
            rows=list(csv.DictReader(f))
        ans={r["name"]:r[field] for r in rows}
        assert len(ans)==len(rows)
        return ans

    saved=records("polynomials","coefficients")
    tests=records("controls","passed")
    def match(name,p):
        assert p==trim([F(x) for x in saved.pop(name).split()]),name
    def compare(tag,ok):
        assert int(tests.pop(tag))==int(ok),tag
    table=[weights(j) for j in range(41)]
    poly={k:interpolate(vals) for k,vals in zip(KEYS,zip(*table))}
    for name,p in poly.items():
        match(name,p)
        assert len(p) <= (41 if name.startswith("F") else 33)
        if details:
            print("273 checked",name,"degree",len(p)-1)
    unit,g,old,h = [poly[k] for k in ("unit","moment","pilot_unit","pilot_moment")]
    assert common(unit,[])==common(old,[])
    compare("pilot_changed",common(g,[])!=common(h,[]))
    signs=[]
    for u in [F(1,4),F(1,3),F(1,2),F(2,3),F(3,4),F(1)]:
        v=F(0)
        for x in reversed(unit):
            v=u*v+x
        assert v
        signs.append(v>0)
    compare("changes",sum(x!=y for x,y in zip(signs,signs[1:]))>=2)
    target=[0,0,0,0,1,0,6,0,15,0,20,0,15,0,6,0,1]
    d=common(unit,g)
    pilot=common(old,h)
    match("pair_gcd",d)
    match("pilot_gcd",pilot)
    compare("pair_shape",d==target)
    compare("pilot_shape",pilot==target)
    compare("pair_root",clean(d))
    for k in reversed(KEYS[2:6]):
        d=common(poly[k],d)
    match("all_gcd",d)
    compare("all_root",clean(d))
    assert not saved and not tests
    print("273 verified metric, moment, Fourier coefficients and common-root tests")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    verify(cli.parse_args().details)
