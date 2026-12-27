"""275. Independent verification from site formulas and modular angle classes."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial,isqrt
from pathlib import Path


D = 1<<96


def circle():
    def atan(k):
        t = sum(Q(1,(2*j+1)*(-1)**j*k**(2*j+1)) for j in range(26))
        return t,t+Q(1,53*k**53)
    a,b = atan(5)
    x,y = atan(239)
    low,high = (16*a-4*y)*D,(16*b-4*x)*D
    assert int(low)==int(high)
    return int(low)


PI = circle()
assert Q(22,7)**47*D<factorial(47)


def interval(x):
    return x*D//1,-((-x*D)//1)


def plus(a,b):
    return a[0]+b[0],a[1]+b[1]


def neg(a):
    return -a[1],-a[0]


def prod(a,b):
    vals = [x*y for x in a for y in b]
    return min(vals)//D,-(-max(vals)//D)


def sign(x):
    return 1 if x[0]>0 else -1 if x[1]<0 else 0


def real(x):
    return interval(x),interval(0)


def conjugate(z):
    return z[0],neg(z[1])


def add(z,w):
    return plus(z[0],w[0]),plus(z[1],w[1])


def mult(z,w):
    return (plus(prod(z[0],w[0]),neg(prod(z[1],w[1]))),
            plus(prod(z[0],w[1]),prod(z[1],w[0])))


def dot(z,w):
    return mult(conjugate(z),w)[0]


def cross(z,w):
    return mult(conjugate(z),w)[1]


def sin(x):
    return series((x+1)%2-1)


@lru_cache(None)
def series(x):
    # Argument interval encloses x*pi. Horner on the odd Taylor terms.
    a,b = x*PI,x*(PI+1)
    z = min(a,b)//1,-(-max(a,b)//1)
    u = neg(prod(z,z))
    # Use ratios of successive coefficients. Rounding 1/45! directly
    # before multiplying by the high powers of z gives a wide interval.
    value = interval(1)
    for k in range(45,2,-2):
        value = plus(interval(1),prod(prod(value,u),interval(Q(1,k*(k-1)))))
    return plus(prod(z,value),(-1,1))


def phase(x):
    return sin(x+Q(1,2)),sin(x)


def turn(xs):
    # Quadrants in a positively oriented frame chosen to avoid vertices.
    n = len(xs)
    for h in range(1,2*n+2):
        base = interval(1),interval(h)
        transformed = [mult(conjugate(base),z) for z in xs]
        if all(sign(x) and sign(y) for x,y in transformed):
            break
    else:
        raise AssertionError("unresolved quadrant")
    quad = {(1,1):0,(-1,1):1,(-1,-1):2,(1,-1):3}
    position = [quad[sign(x),sign(y)] for x,y in transformed]
    count = 0
    for j,z in enumerate(xs):
        step = (position[j]-position[j-1])%4
        if step==2:
            direction = sign(cross(xs[j-1],z))
            assert direction
            step = 2*direction
        elif step==3:
            step = -1
        count += step
    assert count%4==0
    return count//4


def sites(n,c):
    b = n//2
    eps = Q(1,100*n**3)
    rho = Q(1,10**6*n**6)
    for j in range(n):
        theta = Q(2*j,n)
        r,s = phase(theta)
        dc = n if j==0 else 0
        if 2*c==n and n%4==0:
            h = interval([3,2,-1,0][j%4]),interval(Q(1,2))
            ramp = phase(Q(j,2))
            tail = add(real(dc-1-(-1)**j),mult(real(-1),ramp))
            yield add(mult(ramp,h),mult(real(Q(1,100*n)),tail))
        elif 2*c==n:
            alpha = Q(1,100*n*n)
            lam = isqrt(D*D//2)
            a = phase(theta+alpha)[j%2]
            d = prod((lam,lam+1),phase(-theta-2*alpha)[j%2])
            restored = mult((a,d),phase(Q(j%2,2)))
            tail = plus(interval(dc),prod(interval(-2*(1+(-1)**j)),r))
            yield add(mult(real(2),restored),(prod(interval(rho),tail),interval(0)))
        elif c==0 and n<4:
            yield interval(3),interval(dc-1)
        elif c==0 and n==4:
            f = plus(interval(1),plus(r,prod(interval(2),s)))
            yield f,interval((-1)**j)
        elif c%2==0:
            q = Q(2,n)
            a = plus(r,neg(phase(q)[0]))
            diff = plus(phase(2*q)[0],neg(phase(2*theta)[0]))
            a = plus(a,prod(interval(Q(1,n**3)),plus(interval(dc),prod(interval(2),diff))))
            d = prod(interval(eps),sin(2*theta))
            yield mult((a,d),phase(Q(c*j,n)))
        else:
            a,d = phase(Q(j,n))
            w = phase(Q(3*j,n))[0]
            tail = plus(interval(dc),plus(prod(interval(-2),a),prod(interval(-1 if n==3 else -2),w)))
            f = plus(neg(d),prod(interval(rho),tail))
            yield mult((f,prod(interval(eps),w)),phase(Q(c*j,n)))


def transform(x):
    n = len(x)
    out = []
    for k in range(n):
        value = real(0)
        for j,z in enumerate(x):
            value = add(value,mult(z,phase(Q(-2*k*j,n))))
        out.append(value)
    return out


def strict(z):
    return sign(z[0]) or sign(z[1])


def example(n,c):
    x = list(sites(n,c))
    y = [mult(conjugate(z),phase(Q(2*j*c,n))) for j,z in enumerate(x)]
    assert all(strict(z) for z in x+y)
    assert any(strict(add(mult(z,y[0]),mult(w,mult(real(-1),x[0])))) for z,w in zip(x,y))
    f,g = transform(x),transform(y)
    assert all(strict(z) for z in f+g)
    for j,(z,w) in enumerate(zip(f,g)):
        other = conjugate(f[(c-j)%n])
        assert not strict(add(other,mult(real(-1),w)))
        assert not sign(plus(dot(z,z),neg(dot(w,w))))
    u,v = turn(x),turn(y)
    if 2*c==n and n%4==2:
        a = Q(1,100*n*n)
        delta = [Q(4*j,n)+3*a for j in range(n)]
        for z in delta:
            p = min(z%1,1-z%1)
            assert p>=a and (sin(p/2)[0]*100*n*n>D)
        negatives = 0
        for j in range(n):
            def U(t):
                return prod(interval(Q(1,2)),plus(sin(Q(4*j+2,n)+2*t),
                            prod(interval((-1)**j),sin(Q(2,n)))))
            val = plus(U(a),prod(interval(Q(-1,2)),U(2*a)))
            threshold = 1250*n**5 if j in (c-1,c) else n*n
            assert val[1]*threshold< -D or val[0]*threshold>D
            assert sign(cross(x[j],x[(j+1)%n]))==(-1)**j*sign(val)
            negatives += sign(val)<0
        assert negatives%2 and (u+v)%2
    elif 2*c==n:
        assert (u,v)==(0,n//4)
    elif c or n>=4:
        assert u+v==c and u-v==(1 if c%2 else 2)
    else:
        assert u==v==0
    return u,v


def measures(n,c4):
    by_lag = []
    # Identify the angle in units pi/(4n), folding about pi/2.
    for h in range(1,n):
        bins = {}
        for k in range(n):
            phase_index = (8*k+4*h+2*n-c4)%(8*n)
            s = min(phase_index,(4*n-phase_index)%(8*n))
            bins.setdefault(s,[]).append(k)
        for group in bins.values():
            for k in group:
                equal = [u for u in range(n) if u==k or (4*(k+u+h)-c4)%(4*n)==0]
                assert group==equal
        by_lag.append(list(bins.values()))
    need = max(map(len,by_lag))
    assert need==(n if c4%4 else
                  max((n+sum((2*k+h-c4//4)%n==0 for k in range(n)))//2 for h in range(1,n)))
    if n>5:
        return str(need),"",""
    def observable(v):
        raw = []
        for h,row in enumerate(by_lag,1):
            for group in row:
                truth = [0]*4
                for j in group:
                    left,right = v[j],v[(j+h)%n]
                    if min(left,right)>=0:
                        truth[(right-left)%4]+=1
                raw.extend((truth[0]-truth[2],truth[1]-truth[3]))
        return tuple(i>=0 for i in v),tuple(raw)

    seen = {}
    pairs = count = 0
    singles = set()
    for j in range(n):
        for tail in product(range(-1,4),repeat=n-j-1):
            state = (-1,)*j+(0,)+tail
            label = observable(state)
            if sum(label[0])==1:
                singles.add(label[1])
            other = state
            if not c4%4:
                mate = [state[(c4//4-k)%n] for k in range(n)]
                if [k>=0 for k in mate]==list(label[0]):
                    ref = mate[j]
                    other = tuple(-1 if k<0 else (ref-k)%4 for k in mate)
                    assert observable(other)==label
            key = min(state,other)
            assert seen.setdefault(label,key)==key
            count += 1
            pairs += int(state<other)
    assert len(singles)==1 and count==len(seen)+pairs
    assert (pairs>0)==(c4%4==0 and (n,c4)!=(2,4))
    return str(need),str(len(seen)),str(pairs)


def controls():
    bad = [real(i) for i in (1,-2,3,4)]
    assert all(strict(z) for z in transform(bad))
    assert not sign(cross(bad[0],bad[1])) and sign(dot(bad[0],bad[1]))==-1
    lag = []
    for s in (-1,1):
        x = [(93750,0),(25*(-1581-s*1344),25*(2108-s*1008)),(-172800,-s*50400)]
        p = [(interval(r),interval(i)) for r,i in x]
        assert turn(p)==(1+s)//2
        assert all(strict(z) for z in transform(p))
        lag.append(([r*r+i*i for r,i in x],
                    sum(x[j-1][0]*r+x[j-1][1]*i for j,(r,i) in enumerate(x)),
                    sum(x[j-1][0]*i-x[j-1][1]*r for j,(r,i) in enumerate(x))))
    assert lag[0]==lag[1]
    for k,E in enumerate((0,3,3)):
        assert not sign(plus(interval(E-2),prod(interval(2),phase(Q(2*k,3))[0])))
        assert E%3==0
    assert measures(3,6)[0]=="3"


def read(name,columns):
    with (Path(__file__).parent/(name+".csv")).open(newline="") as file:
        reader = csv.reader(file)
        assert next(reader)==columns.split()
        items = list(reader)
    table = {(int(n),tag):tuple(row) for n,tag,*row in items}
    assert len(items)==len(table)
    return table


def main(details):
    checks = read("controls","n geometry frames classes pairs")
    examples = read("cases","n c winding partner")
    print("275",len(examples),"winding examples,",len(checks),"geometries")
    controls()
    for n in range(2,25):
        assert checks.pop((n,"quarter"))==measures(n,2*n-1)
        if n%2:
            assert checks.pop((n,"free"))==measures(n,2*n)
        for c in range(n//2+1):
            key = n,str(c)
            assert checks.pop(key)==measures(n,4*c),key
            if key!=(2,"1"):
                expected = tuple(map(int,examples.pop(key)))
                assert expected==example(n,c),key
                if details and 2*c==n:
                    print("even ring",n,"turns",*expected)
    assert not checks and not examples
    print("275 site constructions and exact folded gaps verified")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
