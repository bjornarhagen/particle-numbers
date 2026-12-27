"""235. Precession with unknown contrast, alias tests and experimental scales."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import ceil, exp, floor, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
RATES = (118,132)   # centidegrees per millisecond
TIMES = ((170,),(351,),(170,351))  # tenths of milliseconds


@lru_cache(None)
def closest(m,n,period,times):
    # d in centidegrees/ms. Multiply by tenths of ms for millidegrees.
    values = [m*u-n*v for u,v in product(RATES,repeat=2)]
    lo,hi = min(values),max(values)
    knots = {Q(lo),Q(hi)}
    speeds = [2*t for t in times]
    if len(times)==2:
        a,b = times
        speeds += [b-a,b+a]
    for h in speeds:
        for k in range(ceil(Q(h*lo,period)),floor(Q(h*hi,period))+1):
            knots.add(Q(k*period,h))
    return min(max(abs(t*d-round(t*d/period)*period) for t in times) for d in knots)


def gaps():
    for bound in (1,2,3,4,9,10):
        for q,full,times in product((1,2),(180,360),TIMES):
            period = full//q
            gap = min(closest(m,n,period*1000,times)
                      for n,m in combinations(range(-bound,bound+1),2))/1000
            yield ("gap",bound,q,period,"+".join(str(Q(t,10)) for t in times),
                   gap,"","")


def derivatives(m,a,b,g):
    # H conjugated by exp(i m θ + i a cos θ). Strip i^(k-l)
    # from the matrix element taking mode l to k.
    def h(l,k):
        if k==l:
            return (m+l)**2+Q(a*a,2)+g
        if abs(k-l)==1:
            return Q(a*(2*m+l+k)-b,2)
        if abs(k-l)==2:
            return Q(a*a,4)
        return 0
    slope = h(0,1)-h(0,-1)
    # 2 |H1|² - 2 Re(H²1) at the first harmonic, in units of i.
    accel = sum(h(0,k)*(2*h(0,k+1)-h(k,1)-h(k,-1)) for k in range(-2,3))
    return slope,accel


def controls():
    yield from gaps()
    for p,q in product(range(2,21),range(1,5)):
        periods = [next(h for h in range(1,p+1) if h*q*r%p==0) for r in (2,1)]
        assert all(((k*q)**2-k*q*q)%(2*q*q)==0 for k in range(2*q*q))
        yield "period",p,q,"","",*periods,""
    for p,m in product((7,8),range(-3,4)):
        v = {-2:1,0:3,1:1j}
        reflected = {-k:c for k,c in v.items()}
        count = 0
        for j,k in product(v,repeat=2):
            d = j-k
            orig = (m+j)**2-(m+k)**2
            mirror = (m-k)**2-(m-j)**2
            assert (orig-(j*j-k*k)-2*m*d)%(2*p)==0
            assert (orig+mirror-4*m*d)%(2*p)==0
            prod = v[j]*v[k].conjugate()*reflected[-k]*reflected[-j].conjugate()
            assert prod.real>0 and prod.imag==0
            count += 1
        yield "mirror",p,m,"","",count,"",""
    for m,a,offset,g in product(range(-3,4),(1,-2),(0,1),(0,100)):
        b = offset*4*m*a
        slope,accel = derivatives(m,a,b,g)
        yield "force",m,a,b,g,slope,accel,offset


def scales():
    mass = 3.818e-26  # Approximate model mass in kg
    for w in (118,125,132):
        speed = Q(w,100)
        radius = 1e6*sqrt(6.62607015e-34/(2*pi*mass*(float(speed)*pi*1000/180)))
        circumference = 2*pi*radius
        yield ("ring",speed,speed*Q(351,10),2*speed,
               *(f"{x:.6f}" for x in (radius,circumference/693,
                                      circumference/(5544*144),circumference/36)))
        for p in (8,16,9):
            delay = 360/(p*speed)
            yield "tick",speed,p,delay,f"{exp(-delay/25.6):.6f}","","",""
    for rate,mult in product((790,793,796),(1,2)):
        frequency = Q(rate,10)
        offsets = [t-j*500*mult/frequency for j,t in enumerate((5,10,17,24,29,35))]
        center = (max(offsets)+min(offsets))/2
        worst = max(abs(x-center) for x in offsets)
        yield "peaks",frequency,mult,center,worst,"","",""


def save(name,fields,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("controls","test M_or_P_or_m q_or_m_or_a period_or_b times_or_g result second offset",
         controls())
    save("scales","test rate angle_or_P_or_step pulse_or_delay_or_start radius_or_decay_or_error point taper3 taper5",
         scales())
