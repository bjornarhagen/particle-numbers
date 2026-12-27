"""Joint work lengths and kinetic floors for moving barriers. Run python run.py 210."""
from fractions import Fraction as R
from math import isqrt
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent
UNIT = 10**10
S = 10**24
CAP = R(939,1000)
CASES = [(1,R(".1"),1),(1,R(".15"),1),(1,R(".5"),1),(10,R(".03"),3)]


def write(name,header,values):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(values)


class Span:
    def __init__(self,a,b=None):
        self.a,self.b = R(a),R(a if b is None else b)
        assert self.a<=self.b

    def __add__(self,u):
        return Span(self.a+u.a,self.b+u.b)

    def __sub__(self,u):
        return Span(self.a-u.b,self.b-u.a)

    def __mul__(self,u):
        assert self.a>=0 and u.a>=0
        return Span(self.a*u.a,self.b*u.b)

    def __truediv__(self,u):
        assert self.a>=0 and u.a>0
        return Span(self.a/u.b,self.b/u.a)

    def square(self):
        return self*self

    def sqrt(self):
        assert self.a>=0
        x,y = isqrt(int(S*S*self.a)),isqrt(int(S*S*self.b))
        return Span(R(x,S),R(y+int(y*y<S*S*self.b),S))

    def code(self):
        n = int(self.a*UNIT)
        assert self.a>=0 and self.b*UNIT < n+1
        return n

    def passed(self):
        assert (self.a**2<=CAP)==(self.b**2<=CAP)
        return int(self.b**2<=CAP)


def pi():
    def angle(q):
        x = sum(R((-1)**i,q**(2*i+1)*(2*i+1)) for i in range(24))
        return Span(x,x+R(1,49*q**49))
    return Span(16)*angle(5)-Span(4)*angle(239)


def scales(w):
    p = pi()
    length = Span(8)*p if w==1 else Span(216)
    C = p*(Span(2)/length).sqrt()
    B = (Span(R(1024*w,3003))-Span(R(16*w,35)).square()/length).sqrt()
    return C,B


def ceilings(check):
    T = Span(CAP).sqrt()
    for w in (1,10):
        C,unit = scales(w)
        for F in map(R,["0","1/4","1/2","3/4",1,2,3,4]):
            dist = abs(F-round(F))
            drive = C*Span(F)
            K0 = (C*Span(dist)).square()
            for n in [1,2,6]:
                if not drive.passed():
                    yield w,F,n,drive.code(),K0.code(),0,"","","",""
                    continue
                factor = Span(n)*unit
                baseline = (T-drive)/factor
                sync = (Span(CAP)-drive.square()).sqrt()/factor
                fixed = ((Span(CAP)-K0).sqrt()-C*Span(F*F-dist*dist).sqrt())/factor
                # At F=0 the ratio is exactly one, on a rounding boundary.
                ratio = ((T+drive)/(T-drive)).sqrt() if F else Span(1)
                if F:
                    assert ratio.code()==(sync/baseline).code()
                else:
                    assert sync.code()==baseline.code()
                if F<=R(1,2):
                    assert sync.code()==fixed.code()
                else:
                    assert fixed.b<sync.a
                if not dist:
                    assert baseline.code()==fixed.code()
                else:
                    assert baseline.b<fixed.a
                if w==1 and F==1:
                    check("ratio"+str(n),int(ratio.a>R("4.5")))
                    if n==1:
                        check("pass67",int(sync.a>R(".67")))
                        check("miss69",int(sync.b<R(".69")))
                if w==1 and n==1 and F in (R(1,2),R(3,4)):
                    h = R("1.1") if F==R(1,2) else R(".54")
                    check("floor"+str(F),int(baseline.b<h<fixed.a))
                yield w,F,n,drive.code(),K0.code(),1,baseline.code(),sync.code(),fixed.code(),ratio.code()


def diagonal(x,y):
    return (x.square()+y.square()).sqrt()


def schedules(check):
    for w,h,F in CASES:
        C,unit = scales(w)
        B = unit*Span(h)
        drive = C*Span(F)
        half = B/Span(2)
        for n in range(1,9):
            separate = drive+B*Span(n)
            optimal = diagonal(drive,B*Span(n))
            lengths,passed = [],[]
            for i in range(9):
                r = R(i,8)
                value = Span(0)
                previous = Span(0)
                for j in range(2*n):
                    dx = drive*Span(r if j%2==0 else 1-r)/Span(n)
                    leg = diagonal(dx,half)
                    value = value+leg
                    assert leg.code()==(Span(3)*diagonal(dx/Span(3),half/Span(3))).code()
                    assert (leg+diagonal(Span(0),Span(0))).code()==leg.code()
                    total = value+(half if j%2==0 else Span(0))
                    if dx.a:
                        assert previous.b<total.a
                    elif j%2:
                        assert previous.code()==total.code()
                    else:
                        assert previous.b<total.a
                    previous = total
                lengths.append(value.code())
                passed.append(value.passed())
                yield w,h,F,n,r,value.code(),passed[-1],separate.code(),separate.passed()
            assert lengths==lengths[::-1]
            assert lengths[4]==optimal.code()<min(lengths[:4])
            assert lengths[0]<separate.code()
            if h in [R(".1"),R(".03")]:
                check("limit"+str(w)+"_"+str(n),passed[4],int(n<=6))
            if h==R(".15") and n==1:
                check("rise",passed[-1])
            if h==R(".5") and n==1:
                check("interior",int(not passed[0] and not passed[8] and passed[4]))


def controls(check):
    for w in (1,10):
        C,unit = scales(w)
        check("empty"+str(w),(C*Span(4)).passed(),0)
        for f in (R(1,2),R(3,4)):
            floor = (C*Span(abs(f-round(f)))).square()
            count = 0
            for m in range(-2,3):
                kinetic = (C*Span(abs(f-m))).square()
                assert kinetic.code()>=floor.code()
                count += kinetic.code()==floor.code()
            check(f"tie_{w}_{f}",count,2 if f==R(1,2) else 1)
        # Reverse one speed increment by adding a loop 1 -> 3/4 -> 1.
        leg = diagonal(C,unit)
        reverse = leg+C/Span(4)+C/Span(4)
        check("reverse"+str(w),int(reverse.a>leg.b))


def main():
    out = []
    def check(key,got,target=1):
        out.append((key,got,target,int(got==target)))
    a,b = list(ceilings(check)),list(schedules(check))
    controls(check)
    write("ceilings","w F pulses drive10 floor10 covered old10 sync10 fixed10 ratio10",a)
    write("schedules","w h F pulses fraction length10 passed separate10 old_passed",b)
    write("controls","test actual target passed",out)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
