"""208. Verify translated moments, clock aliases and current bounds independently."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
VECTORS = {"A":[6,3,2,1],"B":[2,1,6,3]}
M = (-3,-1,1,3)


def table(name,cols,rows):
    n = 0
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==cols.split()
        for left,right in zip(data,rows,strict=True):
            assert left==list(map(str,right)),(name,left,right)
            n += 1
    return n


def join(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]


def multiply(z,w):
    return [z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]]


def norm(z):
    return z[0]**2+z[1]**2


def phase(h,p):
    # It suffices to test sample j=1. All other phases are powers of it.
    residues = set()
    for m in M:
        previous = m*m
        for copy in range(1,2*p+1):
            next_square = (m+copy*h)**2
            residues.add((next_square-previous)%(2*p))
            previous = next_square
    test = len(residues)==1
    assert test==(p!=7 or h%7==0)
    return int(test)


def aliases():
    for name,v in VECTORS.items():
        first,last = {"A":(3,1),"B":(1,3)}[name]
        assert [2*first,first,2*last,last]==v
        initial = -3+4*int(last>first)
        for shift in [8,-8,16,-16,56,-56]:
            assert abs(shift)>max(M)-min(M)
            valid = [phase(shift,c) for c in (7,8,16)]
            for k in [1,6,13,25,61]:
                r = Q(2**k-1,2**k)
                t = r*r
                mass = (1-t)**2
                sums = [mass/(1-t)]
                sums.append((mass+t*sums[0])/(1-t))
                sums.append((mass+t*(sums[0]+2*sums[1]))/(1-t))
                assert sums[0]+r*r==1
                # b_r has one zero and no pole inside the unit circle.
                assert 0<r<1<1/r
                grad = sum(Q(c*c,50)*(m*m*sums[0]+2*m*shift*sums[1]+shift*shift*sums[2])
                           for m,c in zip(M,v))
                fraction = sums[0]*grad/(2*shift**2)
                flag = int(Q(99,100)<fraction<Q(101,100))
                yield name,shift,k,initial+shift,sums[0],grad,fraction,flag,*valid


def intensity(v,r):
    # Factor out exp(−iπ/32). Each amplitude lies in Q(i,√2).
    x,y = [0,0],[0,0]
    for m,c in zip(M,v):
        # The geometric multiplier b_r at exp(−imπ/2).
        if r is None:
            q = [1,0]
        else:
            sign = -1 if m%4==1 else 1
            n = [r,-sign]
            d = [1,-r*sign]
            q = [z/norm(d) for z in multiply(n,[1,-d[1]])]
            assert norm(q)==1
        if m*m==9:
            y = join(y,multiply(q,[Q(c,2),Q(-c,2)]))
        else:
            x = join(x,[c*k for k in q])
    return Q(norm(x)+2*norm(y),50),Q(x[0]*y[0]+x[1]*y[1],25)


def acquisition():
    angle = Q(33,56)
    latest = angle + Q(1,200) + (1+2*angle)/65536
    E = (2**4+6+4+8*angle)/Q(32768)+Q(1,3750)
    return latest,E


def controls():
    for name,v in VECTORS.items():
        baseline = intensity(v,None)
        for k in (1,6,13,25,61):
            r = 1-Q(1,2**k)
            a,b = [x-y for x,y in zip(intensity(v,r),baseline)]
            low,high = Q(1414,1000),Q(1415,1000)
            assert low**2<2<high**2
            def sign(q):
                return (q>0)-(q<0)
            s = sign(a+b*low)
            assert s==sign(a+b*high)!=0
            yield "shift",name,k,a,b,s
    T,E = acquisition()
    assert T<Q(3,5) and 2*E==Q(517813,215040000)
    yield "exposure","","",T,E,1
    delta = Q(1,65536)
    for count in (1,1073741824,1073741825):
        yield "sparse","",count,delta**2*count,Q(1,4),int(count<=2**30)
    for d in (26,25):
        y = 2*(delta**2+Q(22,7*d))
        yield "gradient","",Q(1,d),y,Q(1,4),int(4*y<=1)


def margins():
    for ref,v in VECTORS.items():
        mean = abs(sum(Q(m*c*c,50) for m,c in zip(M,v)))
        square = sum(Q(m*m*c*c,50) for m,c in zip(M,v))
        for p in (10,12,14,16,20,None):
            d = Q(1,1<<p) if p else Q(0)
            a = Q(1,2) if d else Q(0)
            for i in [None,11,12,13,14,15,16,17]:
                g = Q(1,2**i) if i else Q(0)
                T = Q(3,5)
                inv = Q(1,(2+a)**2)-2*g*T
                assert inv>0
                err = d*(1+d)+T*g/inv
                x = Q(517813,215040000)+8*err
                low = Q(8,25)-6*x
                limit = (1-d*d)*low-a*a
                denom = Q(3,25)-x
                core = Q(32,25)-4*x
                assert min(low,denom,core)>0
                k = x*(15+square+12*x)
                j = x*denom*(28+square+4*mean+42*x)+(Q(13,25)+x)*k
                val = (j/(denom*core)+48*x)*Q(22,39)/low
                yield (ref,d,a,g,err,x,val,limit,int(val<1),int(val<2),int(limit>0 and val<2))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    u = table("aliases","ref h k winding tail2 grad2 ratio near clock7 clock8 clock16",aliases())
    v = table("controls","kind ref level a b flag",controls())
    w = table("margins","ref delta beta g error epsilon BW slack one two pass",margins())
    if "--details" in sys.argv:
        print(f"{u} clock constructions, {v} controls, {w} robustness checks")
    print("208 verified")
