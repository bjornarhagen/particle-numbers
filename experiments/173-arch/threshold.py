"""Rational enclosures and near-barrier crossing witnesses."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
PI_LO,PI_HI = F(25,8),F(22,7)
U = 10**210
PRINT = 10**180
ROOT = isqrt(2*U*U)
TURNS = (-137,-3,0,1,2,3,4,7,137)


def save(name,keys,data):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(keys.split())
        writer.writerows(data)


def bounds():
    x,y = F("1.4142"),F("1.415")
    b = F(".955")
    yield "sqrt_lower",x*x,2
    yield "sqrt_upper",2,y*y
    yield "exp_factor",(2+2*y)**2,24
    yield "maximum",2*y/3,25*(1-b**4)/4
    yield "angular",y,PI_LO*b*b/2
    yield "coercivity",1-b*b,F(1,10)
    yield "excess",PI_HI**2/3+F(1,50),4
    yield "short_ring",3,PI_LO
    hi = -(-144*exp_minus(25*ROOT,1)[1]*PRINT//ROOT)
    yield "finite_gap",F(hi,PRINT),F(5,10**14)


def exp_minus(n,d):
    # Enclose exp(−n/(d*U)) in units of 1/U. First divide by 512.
    D = d*U*512
    assert 0<n<D
    def horner(order):
        low = high = U
        for j in range(order,0,-1):
            low,high = U+(-n*high)//(j*D),U-(n*low)//(j*D)
        return low,high
    lo,hi = horner(143)[0],horner(144)[1]
    assert 0<lo<=hi<=U
    for _ in range(9):
        lo = lo*lo//U
        hi = -(-hi*hi//U)
    return lo,hi


def lengths():
    for tag in ("25","8pi","216"):
        def length(pi):
            return 8*pi if tag=="8pi" else F(int(tag))
        def rate(root,L):
            return exp_minus(root*L.numerator,L.denominator)
        lo = rate(ROOT+1,length(PI_HI))[0]*PRINT//(ROOT+1)
        hi = -(-144*rate(ROOT,length(PI_LO))[1]*PRINT//ROOT)
        low = 2*ROOT*PRINT//(3*U)-hi
        high = -(-2*(ROOT+1)*PRINT//(3*U))-lo
        def energy(m,pi):
            L = length(pi)
            v = (2*pi*m/L)**2
            assert v<1
            return L*v*(2-v)/4
        m = 0
        while energy(m+1,PI_HI)*PRINT<=low:
            m += 1
        assert energy(m+1,PI_LO)*PRINT>high
        yield tag,lo,hi,low,high,m,energy(m,PI_HI),energy(m+1,PI_LO)


def turns():
    for m in TURNS:
        q = 2*m-1
        for power in (1,8,40):
            h = F(1,10**power)
            delta = h/(q*q)
            angular = PI_HI**2*q**2*delta/3
            kinetic = h*h/50
            for sign in (-1,1):
                # sign is the direction of the imaginary velocity
                yield (m,power,sign,q,delta,(q+sign)//2,(q-sign)//2,
                       angular,kinetic,angular+kinetic)


def controls():
    h = F(1,10)
    for m in TURNS:
        q = 2*m-1
        # Hold delta fixed at h/q² for the q+1 seam test.
        seam = -((-1)**((q+1)%2))
        wide = PI_HI**2*q**2*h/3+h*h/50
        yield "arc",m,q,0,seam,wide,int(wide<4*h),""
    yield "constant","","","","","","",F(3,4)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    save("bounds","test left right",bounds())
    save("lengths","L gap_lo gap_hi B_lo B_hi largest energy_hi next_energy_lo",lengths())
    save("turns","m power sign q width before after angular kinetic excess",turns())
    save("controls","case m q stopped_det even_slope wide_excess wide_pass zero_energy",controls())
