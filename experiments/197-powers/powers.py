"""197. Test the two obstructions in the prime power argument."""
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
RAYS = [(1,1,-2),(1,2,-3),(1,3,-4)]
LIMIT = 21


def save(name,fields,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def strip(a):
    for p in (2,3,5,7,11,13,17,19):
        while a and a%p==0:
            a //= p
    return a


def validate(x):
    assert strip(x.denominator)==1
    return x


def polynomial(f,n=LIMIT):
    return [validate(Q(f(j))) for j in range(n+1)]


def multiply(*args,n=LIMIT):
    result = [Q(1)]
    for arg in args:
        v = [Q(0)]*(n+1)
        for i,a in enumerate(result):
            for j,b in enumerate(arg):
                if i+j>n:
                    break
                if a and b:
                    v[i+j] += a*b
        result = list(map(validate,v))
    return result


def quotient(a,b,n):
    assert b[0]
    validate(Q(1,b[0]))
    v = []
    for i in range(n+1):
        v.append(validate((a[i]-sum(v[j]*b[i-j] for j in range(i)))/b[0]))
    return v


def derivative(a):
    return [i*x for i,x in enumerate(a) if i]


def slope():
    c = polynomial(lambda j: 0 if j%2 else Q(-3+2*4**j+5**j,factorial(j)),20)
    d = polynomial(lambda j: 0 if j%2 else Q(2*(1+4**j+5**j),factorial(j)),20)
    d[0] += 3
    return quotient(c,d,20)


def local(u):
    up = derivative(u)
    upp = derivative(up)
    a = u[4]
    ss = [(-24,u),(-4*a,multiply(u,u)),(3,multiply(up,up)),
          (-2,multiply(u,upp)),(4,multiply(u,u,u,u))]
    return polynomial(lambda j: sum(c*v[j] for c,v in ss),8)


def direction(u,ray):
    # D = product M, sinh(O)^2 = odd(D)^2/(D(t)D(-t)).
    def moment(k):
        return polynomial(lambda j: Q(sum((k*v)**j for v in (-2,-1,3)),3*factorial(j)))
    D = multiply(*map(moment,ray))
    F = [a*(-1)**j for j,a in enumerate(D)]
    odd = [(a-b)/2 for a,b in zip(D,F)]
    assert not any(odd[:3])
    num = multiply([Q(3)],odd[3:],odd[3:])
    den = multiply(D,F,*[[a*k**j for j,a in enumerate(u) if j>=2] for k in ray])
    R = quotient(num,den,18)
    R[0] -= 1
    assert not any(R[:6])
    RR,RRR = multiply(R,R),multiply(R,R,R)
    W = [validate((R[j]-RR[j]/3+8*RRR[j]/45)/prod(ray)**2) for j in range(6,19)]
    assert W[0]==Q(-5,12)
    validate(1/W[0])
    Z = [Q(1)]
    for i in range(1,13):
        Z.append(validate((W[i]/W[0]-sum(Z[j]*Z[i-j] for j in range(1,i)))/2))
    assert not any(Z[1::2])
    return W[0],Z[::2]


def calculations():
    u = slope()
    a = local(u)
    assert a==[0]*8+[-45]
    rows = [("slope",j,"","",u[j],a[j]) for j in range(9)]
    Z,negative = {},{}
    for k,r in enumerate(RAYS,1):
        value,Z[k] = direction(u,r)
        negative[k] = [sum(Q(v**i,3*prod(r)) for v in r) for i in range(3,16,2)]
        rows.append(("leading",0,k,"",value,1/value))
    minors = []
    for j in range(7):
        power = {k:validate(Q(sum(i**(2*j+3) for i in ray),prod(ray)))
                 for k,ray in enumerate(RAYS,1)}
        for k in power:
            rows.append(("ray",j,k,"",Z[k][j],power[k]))
        if j<3:
            continue
        for k,r in combinations(power,2):
            d = validate(Z[k][j]*power[r]-Z[r][j]*power[k])
            control = negative[k][j]*power[r]-negative[r][j]*power[k]
            assert control==0
            minors.append(d)
            rows.append(("minor",j,k,r,d,control))
    g = gcd(*(d.numerator for d in minors))
    rows.append(("gcd","","","",g,strip(g)))
    return rows,minors,a[-1]


def small(minors,obs):
    for p in (5,7,11,13,17,19,23,29,31,37,41,43):
        cube = sum((j**3-81)%p==0 for j in range(p))
        root = sum((12*j*j+5)%p==0 for j in range(p)) if p>5 else ""
        visible = sum(d.numerator%p!=0 for d in minors) if p>21 else ""
        residue = int(obs)%p if p>12 else ""
        yield p,int(p>19),int(p>21),int(p>12),cube,root,visible,residue


def binomials(p):
    # y degree j. Only the mixed coefficients can contribute.
    for d in [4,*range(p-3,p*p-2,2)]:
        b = [1]
        for i in range(d):
            b.append(b[-1]*(d-i)//(i+1))
        b[0] += 1
        b[-1] += 1
        rhs = [x+y for x,y in zip([0]+b,b+[0])]
        c = 1
        failures = 0
        for j,v in enumerate(rhs,1):
            c = c*(d+4-j)//j
            failures += (2*c-(d+3)*v)%p!=0
        passed = not failures and (d+3)%p!=0
        assert passed==(d in (4,p-1))
        yield "orders",p,p*p,d,failures,int(passed)


def patterns(p,n):
    X = {i%n for i in (-2,-1,3)}
    offsets = {((b-a)%n,(c-a)%n) for a in X for b in X for c in X}
    offsets |= {((-a)%n,(-b)%n) for a,b in offsets}
    offsets.add((0,7))

    def triple(Y,a,b,bar):
        sets = [{(u-w)%n for u in Y} for w in (0,a,b)]
        if bar:
            return n-len(set.union(*sets))
        return len(set.intersection(*sets))

    def delta(Y,bar=False):
        return {u:triple(Y,*u,bar)-triple(Y,-u[0],-u[1],bar) for u in offsets}

    d = delta(X)
    assert delta({(i+p)%n for i in X})==d
    assert delta(X,True)=={k:-v for k,v in d.items()}
    assert d[0,7]==0
    yield "patterns",p,n,len(offsets),sum(map(abs,d.values())),int(any(d.values()))

    # Coefficients of product (z^(p^k)−1)^(p−1), for p^k<n.
    coeff = [(-1)**(p-1-j)*comb(p-1,j)%p for j in range(p)]
    poly = [1]
    while len(poly)<n:
        poly = [c*f%p for c in coeff for f in poly]
    assert poly==[1]*n
    yield "offset",p,n,n-1,len(poly),min(poly)


def controls():
    for p in (23,29):
        yield from binomials(p)
        for n in (p*p,p**3):
            yield from patterns(p,n)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    rows,minors,obs = calculations()
    save("obstructions","kind degree ray1 ray2 value second",rows)
    save("small","p cert directions local beta square minors obstruction",small(minors,obs))
    save("controls","kind p n a b c",controls())
