"""Rational witnesses for the continuum delay argument. Use python run.py 161."""
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**12


def save(label,header,rows):
    with (HERE/(label+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def exp_bounds(x):
    total = sum(x**j/factorial(j) for j in range(25))
    tail = x**25/factorial(25)/(1-x/26)
    return (total*UNIT)//1,-(-((total+tail)*UNIT)//1)


def inequalities():
    pi = F(22,7)
    a = F(101,100)
    R = F(19,20)
    B = F(939,1000)
    root = F(7071,5000)
    yield "sqrt2_lower",root**2,2
    yield "sqrt2_upper",2,F(283,200)**2
    yield "large_radius",B,root*(R-R**3/3)
    yield "small_integral",R/(1-R*R),10
    yield "reserve",11*F(283,200),54
    yield "small_radius",B,2*root/3
    # The free packet and the short-time bounds from 147.
    yield "exponential",100000,sum(F(12**j,factorial(j)) for j in range(31))
    first = 2*pi*140/(64*96)
    second = first**2+2*pi*420/(16*96**2)
    yield "first",first,F(".144")
    yield "second",second,F(".04")
    P = (2*pi)**2*19600*factorial(6)**2/(96*factorial(13))
    yield "two_packets",P,F(".672")
    yield "interior_force",F(4,27),F(".39")**2
    yield "exterior_force",F("1.1")*(F("1.1")**2-1),F(".39")
    yield "error_energy",216*F(".43")**2*F(".075")/640,F(".0048")
    yield "speed_error",2*F(".0048"),F(".164")**2
    yield "integrated",F(".075")*F(".164"),F(".013")
    yield "pointwise",F(".013")**2/216+2*F(".013")*F(".164"),F(".066")**2
    yield "bootstrap",a+F(".066"),F("1.1")
    yield "kinetic",108*(160*(1+a)/100000)**2,F(".0012")
    yield "reference",F(".672") + F(".0012"),F(".821")**2
    yield "remainder",F(".0048"),F(".07")**2
    cost = (F(".821")+F(".07"))**2
    yield "kinetic_gradient",cost,F(".8")
    yield "global",54+cost,55
    yield "small_point",55,54*9
    yield "modulus",55,root*(F(6**3-2**3,3)-4)
    # Supplementary exclusion of a stationary zero.
    low = F(".99")-F(".066")
    high = 1+F(".066")
    yield "outside_packet",max((1-low**2)**2,(1-high**2)**2)/4,F(".006")
    yield "strict_ceiling",24+120*F(".006")+cost,26
    yield "stationary_zero",26,54
    yield "endpoint0",F(".01")*(1+a),F(".0202")
    yield "endpoint1",a-1+(1+a)*(F(".005")+F(".00001")),F(".0202")
    yield "homotopy",F(".066")+F(".0202"),F(".09")
    yield "spatial",216*F(".0202")**2,(F(".31")-F(".013"))**2
    yield "protected",cost+(F("2.1")*F(".31")/2)**2,B
    yield "constant",0,B
    yield "unit_twist",2*pi*pi/216,F(".1")
    # Parameter dependence, compactness and the delayed level.
    yield "jacobian",0,12801-3*6**2
    yield "initial",216*(160*(1+a))**2,4800**2
    yield "joint",2+F(12**2,2*80**2),F("1.5")**2
    yield "lipschitz",110*F("1.5")**2,16**2
    yield "initial_J",108*(160*F(".144"))**2,10**11
    yield "source_J",(81+F(109**2,4)+109)*4800**2,10**11
    yield "exponential_upper",F(exp_bounds(F(368,160))[1],UNIT),10
    yield "exponential_control",10,F(exp_bounds(F(369,160))[0],UNIT)
    yield "room",F(".85")+F(16*4800,10**6),B


def clocks():
    for slope in (368,369):
        lo,hi = exp_bounds(F(slope,160))
        for n in (1,2,4,8,16,32,64):
            unit = F(16*4800,10**(6+n))
            left = int(unit*UNIT*F(lo,UNIT)**n)
            right = -(-(unit*UNIT*F(hi,UNIT)**n)//1)
            margin = 89*UNIT//1000
            status = "pass" if right<margin else "short" if left>=margin else "unclear"
            yield n,slope,n*slope,lo,hi,left,right,margin-right,margin-left,status


def main():
    def bounds():
        for label,x,y in inequalities():
            yield label,x,y,y-x,int(x<y)
    save("bounds","test left right difference strict",bounds())
    save("clocks","n slope time multiplier_lo multiplier_hi loss_lo loss_hi gap_lo gap_hi status",clocks())


if __name__=="__main__":
    main()
