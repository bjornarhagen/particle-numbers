"""Study 267. Rational frame projections in the cyclic orbital."""
import csv
from fractions import Fraction as F
from itertools import product
from math import gcd


def sign(x):
    return int(x>0)-int(x<0)


def norm(v):
    return sum(x*x for x in v)


def cross(a,b):
    return tuple(a[j-2]*b[j-1]-a[j-1]*b[j-2] for j in range(3))


def mag(z):
    # The imaginary coordinate is in units of sqrt(3).
    return z[0]**2+3*z[1]**2


def area(a,b):
    return a[0]*b[1]-a[1]*b[0]


def primitive():
    for n in product(range(-4,5),repeat=3):
        if gcd(*n)==1:
            yield n
    yield (2047,1024,1024)
    yield (2049,1024,1024)


def noise(mid,split,N,w):
    # Test all endpoint signs of the three errors.
    count = 0
    eta,delta = F(1,1000),F(1,100)
    limit = 2*(eta+delta)
    for a,b,c in product((1,-1),repeat=3):
        h = 1-8*(mid+a*eta)
        if abs(h)<=24*delta+8*eta:
            continue
        if h<0:
            guess = 0
        elif not split:
            continue
        else:
            gap = limit-sign(split)*(b-c)*eta
            if split**2<=3*N*gap**2:
                continue
            guess = 2*sign(split)
        assert guess==w
        count += 1
    return count


def orbit(n,chi):
    x,y,z = n
    e = (-y,x,0) if x or y else (1,0,0)
    v = cross(n,e)
    N,E = norm(n),norm(e)
    def bilinear(a,b):
        X,Y,Z = [j*k for j,k in zip(a,b)]
        return (2*X-Y-Z,chi*(Y-Z))

    c = tuple(F(-u,2*N) for u in bilinear(n,n))
    p = tuple((F(a,E)-F(b,N*E))/2 for a,b in zip(bilinear(e,e),bilinear(v,v)))
    q = bilinear(e,v)
    u,t = bilinear(e,n),bilinear(v,n)
    # Twice the unnormalized orbital has squared Frobenius norm 12.
    p0 = mag(c)/2
    s1 = F(N*mag(u)+mag(t),6*E*N*N)
    s2 = (mag(p)+F(mag(q),N*E*E))/6
    d1 = F(area(u,t),E*N)
    d2 = area(p,q)/E
    disc = area(p,q)**2-N*E*E*area(c,p)**2-area(c,q)**2
    w = "" if disc==0 else 2*sign(area(p,q)) if disc>0 else 0
    nodes = sum(sum(a*b for a,b in zip(corner,n))==0
                for corner in product((1,-1),repeat=3))
    h = F(x**4+y**4+z**4,N*N)
    split2 = d2*d2/(3*N)
    assert (p0,d2)==((3*h-1)/4,F(-3*chi*x*y*z,N))
    assert d1==-2*d2 and s1==2*(1-2*p0)/3 and s2==(1+p0)/3
    assert (s1+4*s2,d1+8*d2,s1+16*s2)==(2,6*d2,6+4*p0)

    a,b,c = (F(i*i,N) for i in n)
    assert a+b+c==1 and a*b+b*c+c*a==(1-h)/2 and a*b*c==split2/3
    r2 = 2*p0
    assert 27*a*b*c==1-3*r2+2*(1-F(3,2)*(b+c))*((1-F(3,2)*(b+c))**2-F(9,4)*(b-c)**2)
    assert sign(disc)==sign(1-8*p0)
    assert nodes==(0 if disc else 2 if d2 else 4)
    assert w==("" if nodes else 2*sign(d2) if p0<F(1,8) else 0)
    assert 18*split2<=1 or abs(w)==2
    accepted = noise(p0,d2,N,w)
    return dict(x=x,y=y,z=z,chi=chi,p0=p0,s1=s1,d1=d1,s2=s2,d2=d2,
                nodes=nodes,w=w,accepted=accepted)


def controls(rows):
    by_key = {(r["x"],r["y"],r["z"],r["chi"]):r for r in rows}
    def test(name,a,b,c,good):
        yield dict(test=name,a=a,b=b,c=c,passes=int(good))
    for n in ((1,1,1),(3,1,1),(2047,1024,1024),(2049,1024,1024)):
        a,b = (by_key[(*n,k)]["accepted"] for k in (1,-1))
        want = 8 if n[0]<4 else 0
        yield from test(f"errors_{n[0]}",a,b,want,a==b==want)
    a,b = [by_key[(1,1,1,k)] for k in (1,-1)]
    yield from test("conjugation",a["w"],b["w"],a["p0"],
                    a["w"]==-b["w"]== -2 and a["s2"]==b["s2"])

    lo,hi = F(5,42),F(20,42)
    def features(x):
        q = x,x,1-2*x
        return 2*x*x*q[2],(3*norm(q)-1)/4
    (a,p),(b,q) = map(features,(lo,hi))
    yield from test("low_moments",a*F(3,2),p,q,a==b and p>F(1,8)>q)

    # Use the area and metric of the map z -> alpha z + beta conj(z).
    # Its unscaled metric is [[1-t/2,-t sqrt(3)/2],[...,1+t/2]].
    for i,t in enumerate(map(F,("1/6","1/16","-1/16","1/256","-1/256"))):
        x = F(27,100) if i==0 else F(1,4)+t/8
        det2 = (1-t/2)*(1+t/2)-3*t*t/4
        assert det2==1-t*t and det2>0
        # q = ((1+sqrt(3x))/3, 1/3, (1-sqrt(3x))/3)
        assert 0<3*x<1
        axial = x*(3*(1-t/2)/4+(1+t/2)/4-3*t/4)
        trace = (2*(1-t/2)+(1+t))/3
        # At 1, omega, conjugate omega the intensities are
        # 1-t/2, 1+t, 1-t/2 and q_2 is 1/3.

        assert trace==1 and axial==(1-t)*x
        d2 = det2*(1-3*x)/9
        assert 0<d2< F(1,18)
        p0 = axial/2
        assert 2*(trace-axial)/3==2*(1-2*p0)/3
        b,c = (1-axial)/3,d2/3
        def poly(u):
            return ((u-1)*u+b)*u-c
        discriminant = b*b-4*b**3-4*c-27*c*c+18*b*c
        ok = discriminant>0 and b>0 and c>0 and (1-4*x)*(1-4*axial)<0
        if not i:
            assert b==F(31,120) and c==F(133,19440)
            values = [poly(k) for k in (0,F(1,10),F(1,2),1)]
            ok &= list(map(sign,values))==[-1,1,-1,1]
        yield from test(f"false{i}",t,p0,d2,ok)
    for i in (-1,0,1):
        m = F(128+i,256)
        d2 = (1+2*m)*(1-m)**2/9
        assert d2==(1-3*m*m+2*m**3)/9
        yield from test(f"edge{i}",m,m*m/2,d2,sign(1-18*d2)==i)


if __name__=="__main__":
    rows = [orbit(v,k) for v in primitive() for k in (1,-1)]
    for table,data in (("orbits",rows),("controls",list(controls(rows)))):
        with open(table+".csv","w",newline="") as f:
            w = csv.DictWriter(f,data[0],lineterminator="\n")
            w.writeheader()
            w.writerows(data)
