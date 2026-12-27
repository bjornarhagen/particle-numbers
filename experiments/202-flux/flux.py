"""Work and mode bounds for a driven ring. Run with python run.py 202."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
GRID = 10**24
UNIT = 10**12
CAP = F(939,1000)
SAMPLES = [F(1), F(27,25), F(11,10), F(2), F(3), F(31,10), F(4)]


def output(name,header,rows):
    with (ROOT/(name+".csv")).open("w",newline="") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def root(x):
    if not x:
        return F(0), F(0)
    y = isqrt(int(x*GRID**2))
    assert y*y<=x*GRID**2<(y+1)**2
    return F(y,GRID), F(y+int(y*y<x*GRID**2),GRID)


def angle(x):
    assert 0<=x<=F(1,3)
    total = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(24))
    return total, total+x**49/49


def pi():
    a,b = angle(F(1,5))
    c,d = angle(F(1,239))
    return 16*a-4*d,16*b-4*c


def bound(x,y):
    assert x<=y
    n = int(x*UNIT)
    assert 0<=n and y*UNIT < n+1
    return n


def raw(e):
    # Each function here increases with the input.
    a,b = root(e)
    return root(1+2*a)[0],root(1+2*b)[1]


def sharp(e):
    a,b = root(1+12*e)
    u,v = root((a-1)/3)[0],root((b-1)/3)[1]
    return 3*u-2*angle(u)[1],3*v-2*angle(v)[0]


def threshold(func,energy,lo,hi,pi0,pi1):
    f,g = func(CAP/hi)[0],func(CAP/lo)[1]
    a,b = func(energy/hi)[0],func(energy/lo)[1]
    c,d = root(F(2)) if func is raw else (F(1),F(1))
    return bound((f-b)*lo*c/(2*pi1),(g-a)*hi*d/(2*pi0))


def work(controls):
    a,b = pi()
    c,d = root(F(2))
    for label,x,y in (("25",F(25),F(25)), ("8pi",8*a,8*b), ("216",F(216),F(216))):
        upper = bound(2*a*a/y*(1+a/(y*d))**2,2*b*b/x*(1+b/(x*c))**2)
        controls.append(("single",label,upper+1,int(CAP*UNIT),int(upper+1<CAP*UNIT)))
        for energy in (F(0),F(1,200),F(1,100),F(1,10)):
            r,s = [threshold(func,energy,x,y,a,b) for func in (raw,sharp)]
            key = f"{label}_{energy}"
            controls.append(("improves",key,r+1,s,int(r+1<s)))
            for motion in SAMPLES:
                assert (motion*UNIT).denominator==1
                p,q = int(r>=motion*UNIT),int(s>=motion*UNIT)
                yield label,energy,motion,upper,r,s,p,q
                if not energy and label!="216" and motion in SAMPLES[:3]:
                    controls.append(("raw_"+str(motion),key,p,int(motion==1),int(p==(motion==1))))
                    controls.append(("sharp_"+str(motion),key,q,int(motion<F(11,10)),int(q==(motion<F(11,10)))))
                if energy in (F(1,200),F(1,100)) and label!="216" and motion==1:
                    controls.append(("seed",key,q,int(energy==F(1,200)), int(q==(energy==F(1,200)))))
                if not energy and label=="216" and motion in SAMPLES[-2:]:
                    controls.append(("long_"+str(motion),key,q,int(motion<4),int(q==(motion<4))))


def state(m,flux):
    k = (m-flux)/4
    r = 1-k*k
    assert r>0
    return k,k*k/2-k**4/4,k*r,(1-3*k*k)/r


def modes(controls):
    for flux in map(F,["0","1/2","1","7/3","12/5","3"]):
        for m in (0,1):
            key = f"{flux}_{m}"
            k,e,j,c2 = state(m,flux)
            nearest = int(abs(m-flux)<=F(1,2))
            for n in (-1,1,137):
                assert state(m+n,flux+n)==(k,e,j,c2)
            assert state(-m,-flux)==(-k,e,-j,c2)
            controls.append(("gauge",key,4,4,1))
            unstable = 0
            for index in range(1,5):
                q = F(index,4)
                f = q*q
                h = f+2-2*k*k
                trace = f+h
                det = f*h-(2*k*q)**2
                assert trace>0
                growth = int(det<0)
                damped = int(6*k*k>2+q*q)
                assert damped==growth
                unstable += growth
                yield flux,m,index,k,e,j,nearest,c2,trace,det,growth,damped
            if m==0 and flux in (F(7,3),F(12,5)):
                expected = int(flux==F(12,5))
                controls.append(("instabilities",key,unstable,expected,int(c2<0 and unstable==expected)))


def main():
    checks = []
    rows = list(work(checks))
    branches = list(modes(checks))
    def equal(label,arg,actual,target):
        checks.append((label,arg,actual,target,int(actual==target)))
    a,b = state(0,F(1,2)),state(1,F(1,2))
    equal("tie","1/2",a[1],b[1])
    equal("currents","1/2",a[2],-b[2])
    equal("steady","1",state(0,F(1))[2],F(-15,64))
    q2 = F(1,16)
    cutoff = F(1,3)+q2/6
    equal("det","1",q2*(q2+2-6*cutoff),0)
    x = q2**2/4
    checks.append(("radial","1",x,(1-q2)**2/4,int(0<x<(1-q2)**2/4)))
    for u in (F(1,64),F(1,4),F(1,2),F(1),F(2)):
        a = 1+u*u
        e = u*u/2+3*u**4/4
        equal("stationary",u,e,(3*a*a-4*a+1)/4)
        equal("value",u,2*a*(e-(a-1)**2/4),(u*a)**2)
        equal("slope",u,(3-2/a)*u*a,u+3*u**3)
    output("work","L E0 variation unit12 simple12 optimized12 simple optimized",rows)
    output("modes","flux m index kappa energy_density current nearest speed2 trace det grow0 growD",branches)
    output("controls","test input actual comparison passed",checks)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
