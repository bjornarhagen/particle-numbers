"""235. Check angle ambiguity by intersecting intervals of allowed speeds."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


@lru_cache(None)
def pair(m,n,d,times):
    center = (m-n)*125
    width = 7*(abs(m)+abs(n))
    low,high = center-width,center+width
    # For each time, allow every wrap within half a period of
    # the admissible interval. All lengths use millidegrees.
    ranges = [range((t*low-d//2)//d,(t*high+d//2)//d+1) for t in times]
    best = Q(d)
    for steps in product(*ranges):
        # Intervals in rate space grow from d*k/t with radius error/t.
        # On a line pairwise intersection implies a common point.
        cost = max([0]+[max(t*low-d*k,d*k-t*high) for t,k in zip(times,steps)])
        if len(times)==2:
            a,b = times
            cost = max(cost,Q(d*abs(b*steps[0]-a*steps[1]),a+b))
        best = min(best,cost)
    return Q(best,1000)


def gaps():
    for size in [1,2,3,4,9,10]:
        seen = {}
        for q in (1,2):
            for d in (180//q,360//q):
                for times,tag in [((170,),"17"),((351,),"351/10"),((170,351),"17+351/10")]:
                    g = min(pair(m,n,1000*d,times) for m in range(1,size+1)
                            for n in range(-size,m))
                    if (d,times) in seen:
                        assert seen[d,times]==g
                    seen[d,times] = g
                    yield "gap",size,q,d,tag,g,"",""
        if size==1:
            assert seen[180,(351,)]>40 and seen[90,(351,)]==0
        if size==2:
            assert seen[180,(351,)]==0 and seen[180,(170,351)]>30
        if size==4:
            assert 0<seen[180,(170,351)]<5
        if size==10:
            assert not any(seen.values())
    assert 180-4*Q(5,4)*Q(351,10)==Q(9,2)


def controls():
    yield from gaps()
    for p in range(2,21):
        for q in range(1,5):
            periods = p//gcd(p,2*q),p//gcd(p,q)
            for k in range(2):
                assert (q*k)**2%(2*q*q)==k*q*q
            yield "period",p,q,"","",*periods,""
    for p in (7,8):
        for m in range(-3,4):
            # Pair terms by angular difference and time-phase residue
            # after removing the predicted carrier motion.
            terms = []
            for sign in (1,-1):
                modes = {m:3,m+sign:1j,m-2*sign:1}
                table = {}
                for j,a in modes.items():
                    for k,b in modes.items():
                        q = j-k
                        key = q,sign*q*(j+k-2*m)%(2*p)
                        value = a*b.conjugate()
                        table[key] = table.get(key,0)+(value if sign==1 else value.conjugate())
                terms.append(table)
            assert terms[0]==terms[1]
            yield "mirror",p,m,"","",9,"",""
    for m in range(-3,4):
        for a in (1,-2):
            for offset in (0,1):
                b = [0,4*a*m][offset]
                for g in (0,100):
                    # -2 J' and 4 K'' + 2 U'' with K=(m-a sin θ)^2.
                    sine = -4*(-2*m*a)-2*b
                    yield "force",m,a,b,g,Q(2*a,2),-Q(sine,2),offset


def scales():
    with localcontext() as context:
        context.prec = 42
        h = Decimal("6.62607015e-34")
        pi = Decimal("3.14159265358979323846264338327950288419717")
        mass = Decimal("3.818e-26")
        for w in ("1.18","1.25","1.32"):
            omega = Decimal(w)
            # Square of circumference in μm² from the predicted
            # rotations per second and h/mass.
            length = (h*360*10**9/(mass*omega)).sqrt()
            radius = length/(2*pi)
            point = length/693
            narrow = point/8/144
            broad = length/9/4
            assert 10<radius<12 and narrow*1000<Decimal(".5")<broad<6
            yield ("ring",Q(w),Q(Decimal("35.1")*omega),Q(omega*2),
                   *(f"{v:.6f}" for v in (radius,point,narrow,broad)))
            for p in [8,16,9]:
                delay = Q(36000,p*int(omega*100))
                amp = (-Decimal(360)/(omega*p*Decimal("25.6"))).exp()
                if p==8:
                    assert amp<Decimal(".30")
                    if w=="1.25":
                        assert abs(delay-Q(351,10))<1
                yield "tick",Q(w),p,delay,f"{amp:.6f}","","",""
    marks = [5,10,17,24,29,35]
    for f in map(Q,["79","79.3","79.6"]):
        for step in (1,2):
            gap = 500*step/f
            error = max(abs(marks[j]-marks[k]-(j-k)*gap)
                        for j,k in product(range(6),repeat=2))/2
            t0 = max(t-j*gap-error for j,t in enumerate(marks))
            assert all(abs(t-t0-j*gap)<=error for j,t in enumerate(marks))
            assert (Q(1,4)<error<Q(3,2) if step==1 else error>10)
            yield "peaks",f,step,t0,error,"","",""


def verify(name,fields,expected):
    count = 0
    with (HERE/(name+".csv")).open() as stream:
        reader = csv.reader(stream)
        assert next(reader)==fields.split()
        for actual,want in zip(reader,expected,strict=True):
            assert actual==list(map(str,want)),(name,actual,want)
            count += 1
    return count


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    a = verify("controls","test M_or_P_or_m q_or_m_or_a period_or_b times_or_g result second offset",
               controls())
    b = verify("scales","test rate angle_or_P_or_step pulse_or_delay_or_start radius_or_decay_or_error point taper3 taper5",
               scales())
    if "--details" in sys.argv:
        print(f"{a} orientation and symmetry tests, {b} experimental scale checks")
    print("235 verified")
