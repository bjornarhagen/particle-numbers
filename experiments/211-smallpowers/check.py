"""211. Independent symmetric-form, differential and binomial checks."""
import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
P = [5,7,11,13,17,19]
ORDERS = list(range(3,24,2))
ZERO = (0,)*24


def table(name,fields,rows):
    path = HERE/(name+".csv")
    count = 0
    with path.open() as stream:
        reader = csv.reader(stream)
        assert next(reader)==fields.split()
        for row,data in zip(reader,rows,strict=True):
            assert row==[str(x) if x is not None else "" for x in data],(name,row,data)
            count += 1
    return count


@cache
def lucas(j):
    """x^j+y^j in the basis S^(j-2i) L^i, S=x+y, L=xy."""
    if j<2:
        return (2-j,)
    out = list(lucas(j-1))+[0]*(1-j%2)
    for i,x in enumerate(lucas(j-2)):
        out[i+1] -= x
    return tuple(out)


@cache
def form(p,d):
    # First Y(x)Y(y) by paired indices, multiplied by Y(−S/(1+L)).
    groups = [defaultdict(int) for _ in range(1+d//2)]
    for i in range(d//2+1):
        for j in range(i,d-i+1):
            v = lucas(j-i) if j!=i else (1,)
            for k in range(d-i-j,-1,-2):
                t = (d-i-j-k)//2
                if k==0 and t:
                    continue
                r = (-1)**(k+t)*comb(k+t-1,t) if k else 1
                for b,w in enumerate(v):
                    groups[i+b+t][i,j,k] += r*w
    return tuple([(i,j,k,r%p) for (i,j,k),r in row.items() if r%p] for row in groups)


def signature(p,d,a):
    return tuple(sum(c*a[i]*a[j]*a[k] for i,j,k,c in row if a[i] and a[j] and a[k])%p
                 for row in form(p,d))


@cache
def zpow(e):
    if e<0:
        return tuple(w*(-1)**j for j,w in enumerate(zpow(-e)))
    if e==0:
        return (1,)+ZERO[1:]
    return tuple(sum(comb(e,j)*comb(e+n-j-1,n-j) for j in range(n+1)) for n in range(24))


def make(p,sign=1,scale=1,offset=0):
    a,b,c = (zpow((offset+sign*t)%(p*p)) for t in (-2,-1,3))
    return tuple(scale*(i+j+k)%p for i,j,k in zip(a,b,c))


def canonical(p,sign,scale):
    shifts = [e for e in range(p) if make(p,sign,scale,e)[1]==0]
    assert len(shifts)==1
    choices = [e for e in range(shifts[0],p*p,p) if make(p,sign,scale,e)[p]==0]
    assert len(choices)==1
    return choices[0]


@cache
def examples(p):
    answer = {}
    for scale in range(1,p):
        for sign in [1,-1]:
            if (scale**3-sign)%p:
                continue
            b = canonical(p,sign,scale)
            a = make(p,sign,scale,b)
            assert a[0] not in answer
            answer[a[0]] = a,sign,scale,b
    assert len(answer)==(6 if p%3==1 else 2)
    return answer


@cache
def wanted(p,d):
    return signature(p,d,make(p))


def powers(j):
    return tuple(v if i else v+(-1)**j for i,v in enumerate(lucas(j)))


@cache
def lookup(p,d,m,a):
    # Enumerate all possible assignments to the unknown pair.
    rows = defaultdict(list)
    if m:
        v = powers(d)
        w = (0,)+powers(d-3)
        odd = [m*m*x for x in v]
        even = [-m*a*(x+3*y) for x,y in zip(v,w,strict=True)]
    else:
        odd = [0]+[-a*a*x for x in powers(d-3)]
        even = [0]*len(odd)
    for x in (range(p) if not m or d!=p else [0]):
        for y in (range(p) if m else [0]):
            rows[tuple((x*u+y*v)%p for u,v in zip(odd,even))].append((x,y))
    return dict(rows)


def children(p,d,a):
    m = a[0]
    table = lookup(p,d,m,a[3] if m else a[1])
    free = not m and d>=9 and d!=p+6
    for z in (range(p) if free else [0]):
        t = list(a)
        if free:
            t[d-5] = z
        residual = tuple((x-y)%p for x,y in zip(wanted(p,d),signature(p,d,t)))
        for x,y in table.get(residual,()):
            if m:
                t[d],t[d-3] = x,y
            else:
                t[d-2] = x
            yield tuple(t)


def search(p):
    for m in range(p):
        states = []
        for x in range(p):
            row = [m]+list(ZERO[1:])
            row[3 if m else 1] = x
            if signature(p,3,row)==wanted(p,3):
                states.append(tuple(row))
        rows = []
        expected = examples(p).get(m)
        for d in ORDERS:
            if d>3:
                states = [b for a in states for b in children(p,d,a)]
            assert len(set(states))==len(states)<=100000
            if expected:
                e = expected[0]
                prefix = e[:d-1]+(0,e[d])
                prefix = prefix+ZERO[len(prefix):]
                assert prefix in states
            extra = len(states)-int(bool(expected))
            cols = ("","","")
            if d==23:
                assert bool(states)==bool(expected)
                differences = Counter()
                for a in states:
                    assert all(signature(p,j,a)==wanted(p,j) for j in ORDERS)
                    if a!=prefix:
                        first = next(i for i in range(24) if a[i]!=prefix[i])
                        differences[first] += 1
                if states and p in (17,19):
                    # Post-score argument only. Confirm a full set of p
                    # allowed values at d=p−1, each agreeing below it.
                    assert {a[p-1] for a in states}==set(range(p))
                    assert differences=={p-1:p-1}
                else:
                    assert not differences
                excess = len({s[:21] for s in states})-int(bool(expected))
                cols = (excess,0,min(differences,default=""))
            rows.append((p,m,d,len(states),int(bool(expected)),extra,0,*cols))
        first = next((r[2] for r in rows if r[5]==0),None)
        stable = first is not None and not any(r[5] for r in rows if r[2]>first)
        for row in rows:
            yield (*row,first,int(stable))


def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(13)]


def derivative(a):
    return [Q(((i+1)*a[i+1] if i<12 else 0)-
              ((i-1)*a[i-1] if i>1 else 0),2) for i in range(13)]


def lift():
    # Euler derivative applied to A, expressed with the hyperbolic cosines.
    num,den = [],[]
    for k in range(13):
        a,b,c = (zpow(j)[k] if k%2==0 else 0 for j in (1,4,5))
        num.append(-3*a+2*b+c)
        den.append(2*(a+b+c)+3*int(k==0))
    U = []
    for i,n in enumerate(num):
        val = n-sum(U[j]*den[i-j] for j in range(i))
        U.append(Q(val,den[0]))
    T = derivative(U)
    V = derivative(T)
    cube = mul(mul(U,U),U)
    a,b = [-2*u for u in U],[-2*d for d in T]
    c = [Q(8*int(i==0))+(-2*U[i]-4*V[i]+8*cube[i])/3 for i in range(13)]
    R = [x-y-12*z-24*u for x,y,z,u in zip(mul(a,c),mul(b,b),mul(a,a),a)]
    assert a[2]==b[1]==-24 and a[4]==264 and b[3]==552
    assert R[:11]==[0]*8+[15360,0,-397312]
    for i in range(11):
        yield "coefficient",i,a[i],b[i],c[i],R[i]
    for p in [3]+P:
        if den[0]%p==0:
            assert p==3
            yield "order",p,"","","","undefined"
            continue
        assert all(x.denominator%p for x in U+T+V+a+b+c+R)
        order = min(j for j,v in enumerate(R[:11]) if v.numerator%p)
        assert order==(10 if p==5 else 8)
        yield "order",p,"","","",order


def powers_at(p,d):
    # Pascal rows over the finite field, including both pure terms.
    row = [1]
    for j in range(1,d+1):
        row = [1]+[(x+y)%p for x,y in zip(row,row[1:])]+[1]
        sign = (-1)**j
        yield [(x*sign+int(i==0 or i==j))%p for i,x in enumerate(row)]


def controls():
    for p in P:
        rows = list(powers_at(p,p*p+2))
        for d in list(range(4,p*p-2,2))+[p*p-1]:
            n = p*p if d<p*p-1 else p**3
            # Compare P_{d+3} to every nonzero multiple.
            a = [0]+rows[d-1]+[0]
            b = rows[d+2][1:-1]
            assert rows[d+2][0]==rows[d+2][-1]==0
            v = [(-u-w)%p for u,w in zip(a,a[1:])]
            hit = any([k*u%p for u in v]==b for k in range(1,p))
            assert hit==(d in (p-1,p*p-1) or (p!=7 and d==4))
            yield "order",p,n,d,int(hit),""
        for a,s,l,e in sorted(examples(p).values()):
            for shift in (1,p):
                b = make(p,s,l,e+shift)
                assert all(signature(p,d,b)==wanted(p,d) for d in ORDERS)
                assert b[shift]!=0 and (shift==1 or b[1]==0)
                assert make(p,s,l,(e+shift+p*p-shift))==a
                yield "shift",p,a[0],shift,1,1
            b = list(a)
            b[2] = (b[2]+1)%p
            assert signature(p,3,b)==wanted(p,3)
            assert signature(p,5,b)!=wanted(p,5)
            yield "change",p,a[0],2,5,""


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    counts = table("branches","p m D live predicted extra missing extra20 missing20 exploratory_order first persists",
                   (row for p in P for row in search(p)))
    orders = table("lift","kind index alpha beta gamma R",lift())
    challenges = table("controls","kind p index parameter result normalized",controls())
    if "--details" in sys.argv:
        print(f"{counts} prefix counts, {orders} lifting tests, {challenges} controls")
        print("Degree 23 leaves extras at 17 and 19. Lower-order agreement checked separately.")
        print("The p=7,d=4 proportionality needs k=0 and fails the control.")
    print("211 verified")
