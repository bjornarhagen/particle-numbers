"""208. Exact comparisons for angular leakage at rational sampling times."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent
CASES = [("A",-3,Q(-11,5),Q(173,25)),("B",1,Q(1),Q(77,25))]
POWERS = (1,6,13,25,61)
PI = Q(22,7)
T = Q(3,5)


def save(name,fields,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def phases(h,p):
    # Phase of copy j at frame 1 must be j times that of
    # copy 1 at m=1. The exponent is read mod 2p.
    def angle(m,j):
        return (2*m*h*j+h*h*j*j)%(2*p)
    step = angle(1,1)
    success = True
    for f,j,m in product(range(2*p),range(2*p),(-3,-1,1,3)):
        if f*(angle(m,j)-step*j)%(2*p):
            success = False
    assert success==(2*h%p==h*h%p==0)
    return int(success)


def aliases():
    for tag,winding,mu,kap in CASES:
        for h in (8,-8,16,-16,56,-56):
            checks = [phases(h,p) for p in (7,8,16)]
            for k in POWERS:
                r = 1-Q(1,2**k)
                u = r*r
                d2 = 1-u
                # zeroth, first and second moments on copy indices j≥1
                m0 = d2*d2/(1-u)
                m1 = d2*d2/(1-u)**2
                m2 = d2*d2*(1+u)/(1-u)**3
                assert m0==d2 and m1==1 and m2==(1+u)/d2
                g2 = kap*m0 + 2*h*mu*m1 + h*h*m2
                ratio = d2*g2/(2*h*h)
                assert g2>0
                yield tag,h,k,winding+h,d2,g2,ratio,int(abs(ratio-1)<Q(1,100)),*checks


def sign(a,b):
    if b<0:
        return -sign(-a,-b)
    if a>0:
        return 1
    return int(a*a<2*b*b)-int(a*a>2*b*b)


def camera():
    center = 3*PI/16
    offset = Q(1,65536)
    rate = Q(1,32768)
    width = Q(1,200)
    angle = Q(1,32768)
    tmax = center*(1+rate)+offset+width
    assert tmax<T
    E = 2*Q(1,4096)+6*angle+8*(offset+rate*center)+32*width**2/3
    assert 2*E==Q(517813,215040000)
    return tmax,E


def controls():
    for tag,v in (("A",-8),("B",8)):
        for k in POWERS:
            r = 1-Q(1,2**k)
            x = 2*r/(1+r*r)
            y = (1-r*r)/(1+r*r)
            assert x*x+y*y==1
            a = 12*(x*x-y*y-1)/25
            b = (10*(x*x-y*y-1)-v*2*x*y)/25
            s = sign(a,b)
            yield "shift",tag,k,a,b,s
    tmax,E = camera()
    yield "exposure","","",tmax,E,int(tmax<T)
    for modes in (1,2**30,2**30+1):
        b2 = Q(modes,2**32)
        yield "sparse","",modes,b2,Q(1,4),int(b2<=Q(1,4))
    for k in (26,25):
        b2 = 2*Q(1,2**32)+2*PI/k
        yield "gradient","",Q(1,k),b2,Q(1,4),int(b2<=Q(1,4))


def tolerance(mu,kap,eps):
    # The separate product changes of 204.
    e = eps
    p1 = Q(82,100)*e + e*e
    p2 = Q(318,100)*e + 7*e*e
    p3 = Q(42,100)*e + e*e
    p4 = e+2*e*e
    a = (9+kap)*e + p1+p2+2*p4
    b = (7+4*abs(mu)+kap)*e + 7*p1+p2+24*p3+2*p4
    assert e<Q(8,150)
    bk = a/(Q(12,100)-e)
    bj = (b+(Q(52,100)+e)*bk)/(2*(Q(64,100)-2*e))
    return (bj+48*e)*Q(275,156)/(1-6*e/Q(8,25))


def margins():
    E = camera()[1]
    for tag,w,mu,kap in CASES:
        for p in (10,12,14,16,20,0):
            delta = Q(1,2**p) if p else Q(0)
            beta = Q(1,2) if p else Q(0)
            for i in (0,*range(11,18)):
                g = Q(1,2**i) if i else Q(0)
                x = g*T*(2+beta)**2
                assert 2*x<1
                e = delta+delta**2+x/(1-2*x)
                eps = 2*(E+4*e)
                W = tolerance(mu,kap,eps)
                floor = (1-delta**2)*(Q(8,25)-6*eps)-beta**2
                yield (tag,delta,beta,g,e,eps,W,floor,int(W<1),int(W<2),
                       int(floor>0 and W<2))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("aliases","ref h k winding tail2 grad2 ratio near clock7 clock8 clock16",aliases())
    save("controls","kind ref level a b flag",controls())
    save("margins","ref delta beta g error epsilon BW slack one two pass",margins())
