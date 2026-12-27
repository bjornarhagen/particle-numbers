"""Independent bounds for the finite-length barrier and prescribed crossings."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LOW,HIGH = F(25,8),F(22,7)
UNIT = 10**180
D = 2**760
A = isqrt(2*D*D)
assert A*A<2*D*D<(A+1)**2


def rows(name,keys):
    with (HERE/(name+".csv")).open() as stream:
        table = csv.reader(stream)
        assert next(table)==keys.split()
        for row in table:
            assert len(row)==len(keys.split())
            yield row


def exponential(r,L):
    # Positive series for exp(r*L/D), after dividing by 1024.
    num = r*L.numerator
    den = 1024*L.denominator*D
    assert 0<num<den//2
    a = b = lo = hi = D
    for j in range(1,151):
        a = a*num//(j*den)
        b = -(-b*num//(j*den))
        lo += a
        hi += b
    hi += b
    for _ in range(10):
        lo = lo*lo//D
        hi = -(-hi*hi//D)
    return lo,hi


def gap_lengths(details):
    table = rows("lengths","L gap_lo gap_hi B_lo B_hi largest energy_hi next_energy_lo")
    for tag,target in (("25",1),("8pi",1),("216",3)):
        label,g,h,b,c,k,e,f = next(table)
        assert label==tag
        def cost(pi):
            return 8*pi if tag=="8pi" else F(int(tag))
        # The minimum and maximum correction estimates are evaluations
        # at opposite bounding lengths. Each directed rounding is unique.
        for factor,L,value,up in ((1,cost(HIGH),int(g),False),(144,cost(LOW),int(h),True)):
            x = A*exponential(A,L)[0]
            y = (A+1)*exponential(A+1,L)[1]
            z = UNIT*D*D*factor
            if up:
                assert (value-1)*y<z<=value*x
            else:
                assert value*y<=z<(value+1)*x
        assert 0<int(g)<int(h)<5*UNIT//10**14
        lower = int(b)+int(h)
        higher = int(c)+int(g)
        assert 3*D*lower<2*A*UNIT<2*(A+1)*UNIT<3*D*higher
        assert higher==lower+1 and int(k)==target
        for m,pi,energy in ((target,HIGH,F(e)),(target+1,LOW,F(f))):
            L = cost(pi)
            rho2 = 1-(2*pi*m/L)**2
            assert 0<rho2<=1 and energy==L*(1-rho2**2)/4
        assert F(e)<F(int(b),UNIT)<F(int(c),UNIT)<F(f)
        if tag=="25":
            cap = F(int(h),UNIT)
        if details:
            print(tag,"gap bounds",float(F(int(g),UNIT)),float(F(int(h),UNIT)),
                  "largest reached magnitude",target)
    assert next(table,None) is None
    return cap


def constants(cap):
    p,r = F(7071,5000),F(283,200)
    # Recheck the rational pi bracket by expanding the atan sums
    # and the positive integral of x^4 (1-x)^4/(1+x²) as in 170.
    assert 4*sum(F((-1)**j,d**(2*j+1)*(2*j+1)) for j in range(4) for d in (2,3))>LOW
    poly = [4,0,-4,0,5,-4,1]
    assert sum(F(v,i+1) for i,v in enumerate(poly))==HIGH
    coef = [-4]+[0]*8
    for i,v in enumerate(poly):
        coef[i] += v
        coef[i+2] += v
    assert coef==[0,0,0,0,1,-4,6,-4,1]
    a = F(191,200)**2
    tests = {
        "sqrt_lower":(p*p,2),"sqrt_upper":(2,r*r),
        "exp_factor":(4*(1+r)**2,24),
        "maximum":(2*r/3,F(25,4)*(1-a)*(1+a)),
        "angular":(r,F(25,16)*a),
        "coercivity":(1-a,F(1,10)),
        "excess":(F(484,147)+F(1,50),4),
        "short_ring":(3,LOW),"finite_gap":(cap,F(1,2*10**13)),
    }
    for name,x,y in rows("bounds","test left right"):
        u,v = tests.pop(name)
        assert F(x)==u<v==F(y)
    assert not tests
    # eta²/4 integrated with decay exponent sqrt(2)
    assert 2**2//4==1 and 24**2//4==144
    # Factor the radial integrand before r=b*sin(theta), for every
    # x=r²,y=b² by degree-two interpolation in each variable.
    for x in range(3):
        for y in range(3):
            assert (1-x)**2-(1-y)**2==(y-x)*(2-x-y)


def crossings():
    labels = (-137,-3,0,1,2,3,4,7,137)
    wanted = {(m,p,s) for m in labels for p in (1,8,40) for s in (-1,1)}
    for row in rows("turns","m power sign q width before after angular kinetic excess"):
        m,p,s,q = map(int,row[:4])
        wanted.remove((m,p,s))
        width,a,b,u,v,z = map(F,row[4:])
        assert a==m-int(s<0) and b==a-s and a+b==q
        assert q%2==1
        h = F(1,10**p)
        assert 0<width<=1 and width*q*q==h
        # Integrate the pointwise upper bound on the phase gradient.
        derivative = 2*abs(q)*HIGH/width
        assert u==derivative**2*width**3/12
        assert v==F(25,2)*(h/25)**2
        assert u+v==z<4*h
    assert not wanted
    pending = set(labels)
    short = False
    for tag,m,q,speed,slope,wide,ok,cost in rows(
            "controls","case m q stopped_det even_slope wide_excess wide_pass zero_energy"):
        if tag=="constant":
            assert not short and F(cost)==F(3,4)
            assert not any((m,q,speed,slope,wide,ok))
            short = True
        else:
            assert tag=="arc" and not cost
            pending.remove(int(m))
            level = 2*int(m)
            assert int(q)+1==level and speed=="0"
            assert int(slope)==-1 and level%2==0
            extra = ((2*int(q)*HIGH*10)**2)/12000+F(1,5000)
            assert extra==F(wide)
            assert int(ok)==(extra<F(2,5))==(abs(int(q))==1)
    assert not pending and short


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constants(gap_lengths("--details" in sys.argv))
    crossings()
    print("173 checked barrier estimates, stationary thresholds and 54 crossing formulas")
