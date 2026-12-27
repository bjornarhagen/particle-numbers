"""Rational bounds for convergence after a low-energy checkpoint."""
import csv
from fractions import Fraction as F
from pathlib import Path


HERE = Path(__file__).resolve().parent
LO,HI = F(25,8),F(22,7)
SQRTLO,SQRTHI = F("1.4142"),F("1.415")
BARRIER = F(".939")


def save(table,keys,data):
    with (HERE/(table+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(keys.split())
        writer.writerows(data)


def constants():
    def lower(x):
        return x-x**3/3+x**5/5-x**7/7
    def primitive(r):
        return r-r**3/3
    R = F(".96")
    r = F(".95")
    grid = (0,F(".5"),F(".8"),F(".9"),r)
    yield "pi_lower",LO,4*(lower(F(1,2))+lower(F(1,3)))
    yield "pi_bracket",LO,HI
    yield "sqrt_lower",SQRTLO**2,2
    yield "sqrt_upper",2,SQRTHI**2
    yield "large",BARRIER,SQRTLO*primitive(r)
    yield "rectangles",sum((y-x)/(1-y*y) for x,y in zip(grid,grid[1:])),3
    yield "reserve",4*SQRTHI,F(25,4)
    yield "small",BARRIER,2*SQRTLO/3
    yield "maximum",BARRIER,25*(1-R**4)/4
    yield "angular",SQRTHI,LO*R*R/2
    yield "radial",BARRIER,SQRTLO*primitive(R)
    yield "frequency",1-R*R,F(1,10)
    yield "poincare",1,(F(25)/(2*HI))**2
    # The quadratic part of Delta lies between X/4 and 7X/5.
    d = F(1,24)
    yield "transverse",F(1,2),1-5*(1-R*R)
    yield "delta_low",F(1,8),F(1,4)-d
    yield "delta_high",F(7,5)+d+d*d/4,2
    yield "radial_derivative",F(3,8),F(1,2)-3*d
    yield "corrected_low",F(1,16),F(1,8)-F(1,16)
    yield "corrected_high",2+F(1,16),3
    yield "exponent",F(1,8),F(3,8)/3


def bounds():
    for key,x,y in constants():
        yield key,x,y,y-x,int(x<=y),int(x<y)


def sectors():
    for ring in ("8pi","216"):
        def measures(m,pi):
            L = 8*pi if ring=="8pi" else F(216)
            k = 2*pi*m/L
            return k,L*k**2*(2-k**2)/4
        for m in range(40):
            a,u = measures(m,LO)
            b,v = measures(m,HI)
            if a>=1:
                yield ring,m,a,b,"","","frequency"
                break
            assert b<1 and u<=v
            state = "allowed" if v<=BARRIER else "energy" if u>BARRIER else "unclear"
            yield ring,m,a,b,u,v,state


def rates():
    for ring,gamma in (("8pi",F(1,2)),("216",F(160))):
        def parameters(pi):
            L = 8*pi if ring=="8pi" else F(216)
            P = (L/(2*pi))**2
            eps = min(gamma/2,1/(8*(1+gamma)*P))
            return P,eps/16
        a,hi = parameters(HI)
        b,lo = parameters(LO)
        yield ring,gamma,a,b,lo,hi


def controls():
    # Lower comparison fails at .95 with the chosen rational bound on pi.
    yield "weaker",LO*F(".95")**2/2,SQRTLO
    omega = F(1,10)
    radius2 = 1+omega**2
    cost = omega**2*radius2/2+(1-radius2)**2/4
    yield "undamped",8*HI*cost,BARRIER
    # Two distinct constant states have Delta=0 but positive distance.
    yield "fixed_phase",0,(1-(-1))**2
    k = F(3,4)
    scale = F(1,100)
    freq = F(1,4)
    rho2 = 1-k**2
    yield "perturbation",(6*scale)**2,rho2
    # V=(cos(theta) - 6i sin(theta))/100. Averages of the rotating
    # frame formula. Cubic vanishes by translating by half a period.
    quadratic = freq*freq*(1+36)/4-6*k*freq+rho2/2
    quartic = F(3+72+3*36**2,8*4)
    yield "energy_change_per_length",scale**2*quadratic+scale**4*quartic,0


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    save("bounds","test left right gap passes strict",bounds())
    save("sectors","L magnitude k_lo k_hi energy_lo energy_hi decision",sectors())
    save("rates","L gamma P_lo P_hi rate_lo rate_hi",rates())
    save("controls","test smaller larger",controls())
