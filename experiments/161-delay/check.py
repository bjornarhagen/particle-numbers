"""Check inequalities and the logarithmic delay examples without solving the wave."""
import csv
from fractions import Fraction as F
from math import ceil, comb, floor
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(label):
    with (HERE/(label+".csv")).open() as f:
        return list(csv.DictReader(f))


def exp_units(slope):
    # Independent series enclosure. Use a coarse 1/8 geometric tail ratio.
    x = F(slope,160)
    v = total = F(1)
    for j in range(1,33):
        v *= x/j
        total += v
    assert 0<x/33<F(1,8)
    bottom = floor(total*10**12)
    upper = ceil((total+v/7)*10**12)
    assert upper==bottom+1
    return bottom,upper


def audit():
    rows = read("bounds")
    by_name = {q["test"]:q for q in rows}
    assert len(by_name)==len(rows)
    def strict(key,left,right):
        z = by_name.pop(key)
        assert F(z["left"])==left and F(z["right"])==right,key
        assert F(z["difference"])==right-left and int(z["strict"])==int(left<right)
        assert left<right,key

    r = F(".95")
    lo,hi = F("1.4142"),F("1.415")
    barrier = F(".939")
    strict("sqrt2_lower",lo*lo,2)
    strict("sqrt2_upper",2,hi*hi)
    strict("large_radius",barrier,r*lo*(1-r**2/3))
    strict("small_integral",r/(1-r*r),10)
    strict("reserve",hi*11,216//4)
    strict("small_radius",barrier,F(2,3)*lo)
    # The remainder in the radial inequality factors into nonnegative terms.
    a,b = [1,-2,1],[1,5,3]
    product = [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k)
               for k in range(5)]
    assert product==[1,3,-6,-1,3]

    # Integral of x^4(1-x)^4/(1+x²) is 22/7−π.
    quotient = [4,0,-4,0,5,-4,1]
    poly = [-4]+[0]*8
    for i,q in enumerate(quotient):
        poly[i] += q
        poly[i+2] += q
    assert poly==[0]*4+[1,-4,6,-4,1]
    pi = sum(F(q,i+1) for i,q in enumerate(quotient))
    assert pi==F(22,7)
    exp12 = term = F(1)
    for j in range(1,31):
        term *= F(12,j)
        exp12 += term
    strict("exponential",100000,exp12)

    derivative = 2*pi*F(140,96*64)
    curvature = derivative**2 + 2*pi*F(420,16*96**2)
    integral = sum(F((-1)**i*comb(6,i)*140**2,7+i) for i in range(7))
    strict("first",derivative,F(".144"))
    strict("second",curvature,F(".04"))
    strict("two_packets",integral*pi*pi/24,F(".672"))
    A = F("1.1")
    strict("interior_force",F(4,27),F(".39")**2)
    strict("exterior_force",A**3-A,F(".39"))
    force = F(".39")+F(".04")
    dt = F(12,160)
    error = F(".0048")
    strict("error_energy",F(216,4*160)*force**2*dt,error)
    strict("speed_error",2*error,F(".164")**2)
    strict("integrated",dt*F(".164"),F(".013"))
    strict("pointwise",F(".013")*(F(".013")/216+F(".328")),F(".066")**2)
    strict("bootstrap",F("1.076"),A)
    strict("kinetic",108*F(".003216")**2,F(".0012"))
    strict("reference",F(".6732"),F(".821")**2)
    strict("remainder",error,F(".07")**2)
    cost = F(".891")**2
    strict("kinetic_gradient",cost,F(".8"))
    strict("global",54+cost,55)
    strict("small_point",55,216*F(9,4))
    strict("modulus",55,lo*F(196,3))
    strict("outside_packet",(1-F(".924")**2)**2/4,F(".006"))
    assert 1-F(".924")**2>F("1.066")**2-1
    strict("strict_ceiling",F("24.72")+cost,26)
    strict("stationary_zero",26,54)
    strict("endpoint0",F(".0201"),F(".0202"))
    strict("endpoint1",F(".0200701"),F(".0202"))
    strict("homotopy",F(".0862"),F(".09"))
    strict("spatial",F(".0202")**2*216,F(".297")**2)
    strict("protected",cost+F(".3255")**2,barrier)
    strict("constant",0,barrier)
    strict("unit_twist",pi**2/108,F(".1"))

    alpha = 80
    jac = 1+2*alpha**2
    strict("jacobian",0,jac-3*36)
    assert F(jac,2*alpha)-alpha==F(1,160)
    strict("initial",216*F("321.6")**2,4800**2)
    strict("joint",2+F(72,alpha**2),F(9,4))
    strict("lipschitz",110*F(9,4),256)
    strict("initial_J",108*F("23.04")**2,10**11)
    strict("source_J",4800**2*81+523200**2//4+523200*4800,10**11)
    strict("exponential_upper",F(exp_units(368)[1],10**12),10)
    strict("exponential_control",10,F(exp_units(369)[0],10**12))
    strict("room",F(".9268"),barrier)
    assert not by_name
    return len(rows)


def clocks(details):
    rows = read("clocks")
    pairs = {(int(r["slope"]),int(r["n"])):r for r in rows}
    assert len(pairs)==len(rows)==14
    for slope in (368,369):
        lo,hi = exp_units(slope)
        for i in range(7):
            n = 2**i
            row = pairs[slope,n]
            factor = F("0.0768")*10**12
            left = floor(factor*F(lo,10**13)**n)
            right = ceil(factor*F(hi,10**13)**n)
            margin = 89*10**9
            status = "pass" if right<margin else "short" if left>=margin else "unclear"
            expected = n,slope,n*slope,lo,hi,left,right,margin-right,margin-left,status
            assert tuple(row.values())==tuple(map(str,expected))
            if details:
                print(slope,n,status,"gap lower bound",float(F(margin-right,10**12)))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    count = audit()
    clocks("--details" in sys.argv)
    print("161 checked",count,"inequalities and 14 delay comparisons")
