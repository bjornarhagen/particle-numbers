"""273. Weighted signed volumes on fixed first-axis phase tori."""
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def trim(a):
    n = len(a)
    while n and not a[n-1]:
        n -= 1
    return tuple(a[:n])


def plus(*xs):
    p = [0]*max(map(len,xs),default=0)
    for a in xs:
        for i,c in enumerate(a):
            p[i] += c
    return trim(p)


def scale(k,x):
    return tuple(k*c for c in x) if k else ()


def times(x,y):
    p = [0]*(len(x)+len(y))
    for j,b in enumerate(y):
        for i,a in enumerate(x):
            p[i+j] += a*b
    return trim(p)


def det(A):
    if len(A)==1:
        return A[0][0]
    return plus(*(scale((-1)**j,times(v,det([row[:j]+row[j+1:] for row in A[1:]])))
                  for j,v in enumerate(A[0]) if v))


def rotate(i,j):
    # coefficient of y^i in (x+t y)^(4-j) (y-t x)^j
    z = [0]*5
    for k in range(j+1):
        if 0<=i-k<=4-j:
            z[j+i-2*k] += comb(4-j,i-k)*comb(j,k)*(-1)**(j-k)
    return trim(z)


J = range(5)
C = [comb(4,j) for j in J]
W = [1,1,1,1,2]
B = [x*y for x,y in zip(W,C)]
M = [[rotate(i,j) for j in J] for i in J]
Z = sum(a*b for a,b in zip(W,B))
HH = ("unit","moment","F0","F1","F2","F3")


@cache
def edge(i,j,k):
    return times(M[i][j], M[i][k])


def weighted(j,k):
    a,b = min(j,k),max(j,k)
    return (4-a)*B[a]*W[b] if b==a+1 else 0


def spin():
    assert Z==19 and [x*y for x,y in zip(W,B)] == [1,4,6,4,4]
    # Check coefficients of every ordered exp(i(theta_j-theta_k)).
    identity = (1,0,4,0,6,0,4,0,1)
    common = (1,0,3,0,3,0,1)
    bad = False

    for j,k in product(J,repeat=2):
        norm = plus(*(scale(Q(1,C[i]),edge(i,j,k)) for i in J))
        assert norm == (scale(Q(1,C[j]),identity) if j==k else ())
        moment = plus(*(scale(Q(2-i,C[i]),edge(i,j,k)) for i in J))
        r = (2-j)*B[j]*W[j] if j==k else 0
        expected = times(common,(r,-weighted(j,k),-r))
        assert scale(B[j]*B[k],moment)==expected
        if j!=k and scale(W[j]*W[k],moment)!=expected:
            bad=True
    assert bad
    assert 9-4*(5-4)>0>9-4*(5+4)


def phase_integrals():
    # Frequencies theta_j-theta_k and their aggregate edge weights.
    incidence = {tuple(int(j==i)-int(k==i) for i in J):(j,k)
                 for j,k in product(J,repeat=2) if j!=k}
    target = (1,0,-2,0,1)
    coeff = {(label,l):() for label in HH for l in range(-2,3)}
    pilot = {"pilot_unit":(), "pilot_moment":()}
    ntrees = 0
    for arcs in combinations(combinations(J,2),4):
        D = [[(int(j==i)-int(k==i),) for i in range(4)] for j,k in arcs]
        delta = det(D)
        if not delta:
            continue
        assert delta in [(1,),(-1,)]
        ntrees += 1
        raw = det([[edge(i,j,k) for j,k in arcs] for i in range(4)])
        base = scale(delta[0]*prod(B[j]*B[k] for j,k in arcs),raw)
        alt = scale(delta[0]*prod(W[j]*W[k] for j,k in arcs),raw)
        degrees = [sum(i in arc for arc in arcs) for i in J]
        for signs in product((-1,1),repeat=4):
            p = [sum(v*((i==j)-(i==k)) for v,(j,k) in zip(signs,arcs)) for i in J]
            sign = prod(signs)

            for l in range(-2,3):
                diff = tuple(l*m-v for m,v in zip(target,p))
                if not any(diff):
                    key = "unit",l
                    coeff[key] = plus(coeff[key],scale(sign,base))
                    if l==1:
                        assert degrees == [1,2,2,2,1]
                        pilot["pilot_unit"] = plus(pilot["pilot_unit"],scale(sign,alt))
                elif diff in incidence:
                    j,k = incidence[diff]
                    key = "moment",l
                    coeff[key] = plus(coeff[key],scale(sign*weighted(j,k),base))
                    for i in range(4):
                        key = f"F{i}",l
                        term = scale(sign*B[j]*B[k],times(edge(i,j,k),base))
                        coeff[key] = plus(coeff[key],term)
                    if l==1:
                        extra = [x+(i==j)+(i==k)-u for i,(x,u) in
                                 enumerate(zip(degrees,[1,2,2,2,1]))]
                        assert sorted(extra)==[0,0,0,0,2]
                        pilot["pilot_moment"] = plus(pilot["pilot_moment"],scale(sign*weighted(j,k),alt))
    assert ntrees == 125
    out = {}
    for key in HH:
        assert coeff[key,1]==coeff[key,-1]
        assert not any(coeff[key,l] for l in [-2,0,2])
        out[key] = coeff[key,1]
        assert len(out[key]) <= (41 if key.startswith("F") else 33)
    return dict(out,**pilot)


def div(a,b):
    assert b
    q = [Q(0)]*max(0,len(a)+1-len(b))
    while len(a)>=len(b):
        d = len(a)-len(b)
        q[d] = Q(a[-1],b[-1])
        a = plus(a,scale(-q[d],(0,)*d+b))
    return trim(q),a


def monic(a):
    assert a
    return scale(Q(1,a[-1]),a)


def gcd(*seq):
    result = ()
    for a in seq:
        while a:
            result,a = a,div(result,a)[1]
    return monic(result)


def at(a,t):
    return sum(v*t**i for i,v in enumerate(a))

def count(f):
    while f and not f[0]:
        f = f[1:]
    right = int(not at(f,1))
    while not at(f,1):
        f,rem = div(f,(-1,1))
        assert not rem
    if len(f)<=1:
        return right
    def derivative(p):
        return trim([j*p[j] for j in range(1,len(p))])
    f,rem = div(f,gcd(f,derivative(f)))
    assert not rem
    chain = [f,derivative(f)]
    while chain[-1]:
        chain.append(scale(-1,div(*chain[-2:])[1]))
    def variations(x):
        v = [at(p,x) for p in chain]
        v = [z for z in v if z]
        return sum(z*y<0 for z,y in zip(v,v[1:]))
    return right+variations(0)-variations(1)


def main():
    spin()
    polys = phase_integrals()
    checks = {}
    def test(tag, ok):
        checks[tag] = int(ok)
    test("pilot_changed",not polys["moment"] or monic(polys["pilot_moment"])!=monic(polys["moment"]))
    assert monic(polys["pilot_unit"])==monic(polys["unit"])
    phases = [Q(1,4),Q(1,3),Q(1,2),Q(2,3),Q(3,4),Q(1)]
    values = [at(polys["unit"],t) for t in phases]
    assert all(values)
    test("changes",sum(u*v<0 for u,v in zip(values,values[1:]))>=2)
    target = (0,)*4+tuple(comb(6,i//2) if not i%2 else 0 for i in range(13))
    for tag, names in [("pilot",["pilot_unit","pilot_moment"]),
                       ("pair",HH[:2]),("all",HH)]:
        d = gcd(*(polys[label] for label in names))
        polys[tag+"_gcd"] = d
        if tag!="all":
            test(tag+"_shape",d==target)
        if tag!="pilot":
            test(tag+"_root",count(d)==0)

    with (ROOT/"polynomials.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(("name","coefficients"))
        for tag,p in polys.items():
            w.writerow((tag," ".join(map(str,p)) or "0"))
    with (ROOT/"controls.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(("name","passed"))
        w.writerows(checks.items())
    print("273 misses",[k for k,v in checks.items() if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
