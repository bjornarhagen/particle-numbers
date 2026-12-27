"""275. Exact gap classes and certified polygon crossings from Fourier data."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial,isqrt


S = 1<<84


def machin():
    def bound(n):
        value = sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(24))
        return value,value+F(1,49*n**49)
    a,b = bound(5)
    u,v = bound(239)
    return 16*a-4*v,16*b-4*u


PI,UP = machin()
assert 3<PI<=UP<F(22,7) and (UP-PI)*S<1
assert F(22,7)**49*S<factorial(49)


class Ball:
    """Integer centers and outward absolute errors, both scaled by S."""
    def __init__(self,v,e=None):
        if e is None:
            self.v = int(v*S)
            self.e = int(self.v!=v*S)
        else:
            self.v,self.e = v,e

    def __add__(self,y):
        return Ball(self.v+y.v,self.e+y.e)

    def __neg__(self):
        return Ball(-self.v,self.e)

    def __sub__(self,y):
        return self+(-y)

    def __mul__(self,y):
        err = abs(self.v)*y.e+abs(y.v)*self.e+self.e*y.e
        return Ball(self.v*y.v//S,1+(err+S-1)//S)

    def sign(self):
        return 1 if self.v>self.e else -1 if self.v< -self.e else 0

    def strong(self):
        x = self.sign()
        assert x,"unresolved sign"
        return x


def exp_pi(a):
    return trig((a+1)%2-1)


@lru_cache(None)
def trig(a):
    x = int(a*PI*S)
    # The argument error is below 2/S. Each final division costs <1/S.
    den = factorial(48)*S**48
    terms = [(-1)**(j//2)*(x**j)*(den//(S**j*factorial(j))) for j in range(49)]
    return tuple(Ball(sum(terms[j::2])*S//den,4) for j in range(2))


def times(x,y):
    a,b = x
    c,d = y
    return a*c-b*d,a*d+b*c


def product_sum(terms):
    a,b = Ball(0),Ball(0)
    for x,y in terms:
        a,b = a+x,b+y
    return a,b


def power(x):
    a,b = x
    return a*a+b*b


def hermitian(x):
    return x[0],-x[1]


def incompatible(x,y):
    return any((a-b).sign() for a,b in zip(x,y))


def wind(z):
    n = len(z)
    # Cross the ray through (m,1), taking a positive turn from below.
    assert all(power(a).strong()>0 for a in z)
    for m in range(1,n+2):
        sides = [(Ball(m)*b-a).sign() for a,b in z]
        if all(sides):
            break
    else:
        raise AssertionError("unresolved ray")
    count = 0
    for j in range(n):
        if sides[j-1]!=sides[j]:
            orient = times(hermitian(z[j-1]),z[j])[1].strong()
            if orient==sides[j]:
                count += orient
    return count


def gap_groups(n,c):
    # c=n/2-n*phi/pi, including nonintegral c.
    phi = F(1,2)-c/n
    cos = [exp_pi(F(2*k,n)+phi)[0] for k in range(n)]
    groups = []
    for h in range(1,n):
        gaps = [Ball(2)*(cos[k]-cos[(k+h)%n]) for k in range(n)]
        blocks = defaultdict(list)
        for k,g in enumerate(gaps):
            r = (c-k-h)%n
            partner = k if r.denominator!=1 else int(r)
            assert not (g-gaps[partner]).sign()
            blocks[min(k,partner)].append(((k+h)%n,k))
        fixed = sum((2*j+h-c)%n==0 for j in range(n))
        expected = n if c.denominator!=1 else (n+fixed)//2
        assert len(blocks)==expected
        distinct = sorted((gaps[k] for k in blocks),key=lambda v:v.v)
        for a,b in zip(distinct,distinct[1:]):
            assert (b-a).strong()>0
        assert (Ball(4*PI)-(distinct[-1]-distinct[0])).strong()>0
        groups.append(list(blocks.values()))
    q = max(map(len,groups))
    assert max(sum(len(t) for t in row) for row in groups)==n
    # At a largest block count the shortened matrix has q-1 independent
    # rows (take any q-1 columns) and q columns.
    assert any(len(row)>q-1 for row in groups)
    return groups


def exhaustive(n,c,groups):
    seen = defaultdict(set)
    for z in product((0,1,-1,1j,-1j),repeat=n):
        if next((x for x in z if x),0)!=1:
            continue
        values = tuple(sum(z[i]*z[j].conjugate() for i,j in group)
                       for row in groups for group in row)
        seen[tuple(x*x.conjugate() for x in z),values].add(z)
    pairs = 0
    for members in seen.values():
        z = next(iter(members))
        expected = {z}
        if c.denominator==1:
            mate = [z[(int(c)-j)%n].conjugate() for j in range(n)]
            lead = next(x for x in mate if x)
            if [abs(x) for x in mate]==[abs(x) for x in z]:
                expected.add(tuple(lead.conjugate()*x for x in mate))
        assert members==expected
        pairs += int(len(members)==2)
    assert len(seen)+pairs==(5**n-1)//4
    assert (pairs>0)==(c.denominator==1 and (n,c)!=(2,1))
    return len(seen),pairs


def spectrum(n,c):
    b = n//2
    eps = F(1,100*n**3)
    tiny = F(1,10**6*n**6)
    def z(a=0,t=0):
        return Ball(a),Ball(t)
    if 2*c==n:
        if n%4==0:
            out = [z(F(1,100*n)) for _ in range(n)]
            out[0] = out[n//4] = z(1,F(1,2))
            out[b] = z(1,F(-1,2))
            return out
        u = F(1,100*n*n)
        lam = Ball(isqrt(S*S//2),1)
        out = [z(tiny) for _ in range(n)]
        out[1],out[b-1] = exp_pi(u),exp_pi(-u)
        out[-1] = times((Ball(0),lam),exp_pi(-2*u))
        out[b+1] = times((Ball(0),lam),exp_pi(2*u))
        return out
    if not c and n<4:
        return [z(3)]+[z(0,1)]*(n-1)
    if not c and n==4:
        return [z(1),z(F(1,2),-1),z(0,1),z(F(1,2),1)]
    if c%2:
        out = [z(tiny) for _ in range(n)]
        out[(c+1)//2],out[(c-1)//2] = z(0,F(1,2)),z(0,F(-1,2))
        for k in ((c+3)//2,(c-3)//2):
            out[k%n] = z(0,eps if n==3 else eps/2)
        return out
    out = [z(F(1,n**3)) for _ in range(n)]
    j = c//2
    mid = (Ball(1)+Ball(2)*exp_pi(F(4,n))[0])*Ball(F(1,n**3))-exp_pi(F(2,n))[0]
    assert mid.strong()<0
    out[j] = mid,Ball(0)
    out[j-1] = out[j+1] = z(F(1,2)+F(1,n**3))
    out[j-2],out[j+2] = z(-eps/2),z(eps/2)
    return out


def synthesize(a):
    n = len(a)
    return [product_sum(times(z,exp_pi(F(2*j*k,n))) for k,z in enumerate(a))
            for j in range(n)]


def margins(n,a):
    b = n//2
    special = (0,b,n//4) if n%4==0 else (1,b-1,n-1,b+1)
    core = synthesize([x if i in special else (Ball(0),Ball(0)) for i,x in enumerate(a)])
    if not n%4:
        y = [times(x,exp_pi(F(-j,2))) for j,x in enumerate(core)]
        assert all(not (v-Ball(F(1,2))).sign() for _,v in y)
        for j in range(n):
            assert times(hermitian(y[j-1]),y[j])[0].strong()==(-1 if j%4==2 else 1)
        return
    y = [times(x,(Ball(0),Ball(F(-1,2))) if j%2 else (Ball(F(1,2)),Ball(0)))
         for j,x in enumerate(core)]
    for j in range(n):
        shift = exp_pi(F(4*j,n)+F(3,100*n*n))[0]
        assert 1-F(abs(shift.v)+shift.e,S)>F(2,(100*n*n)**2)
        dot = times(hermitian(y[j]),y[(j+1)%n])[0]
        limit = F(1,1250*n**5) if j in (b-1,b) else F(1,n*n)
        assert abs(dot.v)-dot.e>limit*S
        if j in (b-1,b):
            assert dot.strong()==(-1 if j==b-1 else 1)


def example(n,c):
    a = spectrum(n,c)
    mate = [hermitian(a[(c-k)%n]) for k in range(n)]
    # Positivity of |z|² only needs one nonzero component. A tiny
    # sideband can have squared power below the absolute grid spacing.
    assert all(x.sign() or y.sign() for x,y in a)
    assert all(not (power(v)-power(w)).sign() for v,w in zip(a,mate))
    assert any(incompatible(times(z,mate[0]),times(y,a[0])) for z,y in zip(a,mate))
    x,other = synthesize(a),synthesize(mate)
    assert all(not incompatible(y,times(exp_pi(F(2*j*c,n)),hermitian(x[j])))
               for j,y in enumerate(other))
    u,v = wind(x),wind(other)
    if 2*c==n:
        margins(n,a)
        if n%4==0:
            assert (u,v)==(0,n//4)
        else:
            assert (u-v)%2
    elif not c and n<4:
        assert u==v==0
    else:
        d = 1 if c%2 else 2
        assert (u,v)==((c+d)//2,(c-d)//2)
    return n,c,u,v


def negative():
    # Small Gaussian integer products and sums stay below 2^53.
    bad = [1,-2,3,4]
    assert all(sum(v*(-1j)**(j*k) for j,v in enumerate(bad)) for k in range(4))
    assert bad[0]*bad[1]<0
    data = []
    for s in (1,-1):
        l = 24+s*7j
        x = [150*625,25*(-3+4j)*l*l,-288*25*l]
        assert abs(x[-1])>abs(x[0])+abs(x[1])
        y = [(Ball(int(z.real)),Ball(int(z.imag))) for z in x]
        assert wind(y)==(1 if s==1 else 0)
        data.append(([z*z.conjugate() for z in x],
                     [sum(x[(j+h)%3]*v.conjugate() for j,v in enumerate(x)) for h in range(3)]))
    assert data[0]==data[1]
    energies = (0,3,3)
    assert len({(2*k)%6 for k in energies})==1
    assert max(map(len,gap_groups(3,F(3,2))))==3


def run():
    negative()
    cases,controls = [],[]
    for n in range(2,25):
        for tag in [*range(n//2+1),"quarter"]+(["free"] if n%2 else []):
            c = F(n,2)-F(1,4) if tag=="quarter" else F(n,2) if tag=="free" else F(tag)
            groups = gap_groups(n,c)
            size = max(map(len,groups))
            a,b = exhaustive(n,c,groups) if n<=5 else ("","")
            controls.append((n,tag,size,a,b))
            if c.denominator==1 and (n,c)!=(2,1):
                cases.append(example(n,int(c)))
    for name,head,rows in (("cases","n c winding partner",cases),
                           ("controls","n geometry frames classes pairs",controls)):
        with open(name+".csv","w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(head.split())
            writer.writerows(rows)
    print("275 verified",len(cases),"pairs and",len(controls),"geometries")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
