"""Gross–Pitaevskii work bounds with a moving repulsive barrier. Run python run.py 205."""
from fractions import Fraction as F
import csv
from math import comb, isqrt
from pathlib import Path


HOME = Path(__file__).resolve().parent
S = 10**24
U = 10**12
CAP = F(939,1000)
WIDTHS = list(map(F,[".01","1","4","10"]))
HEIGHTS = list(map(F,[".01",".03",".1",".15",".3","1","2"]))


def output(name,header,rows):
    with (HOME/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def root(x,i):
    assert x>=0
    n = isqrt(int(S*S*x))
    return F(n+int(i and n*n<S*S*x),S)


def pi():
    def arctan(q):
        lower = sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(24))
        return lower,lower+F(1,49*q**49)
    a,b = arctan(5)
    x,y = arctan(239)
    return 16*a-4*y,16*b-4*x


def moment(p):
    return sum(F((-1)**j*comb(p,j),2*j+1) for j in range(p+1))


def classify(pair):
    a,b = pair
    assert 0<=a<=b and int(a*U)==int(b*U)
    assert (a*a<=CAP)==(b*b<=CAP)
    return int(a*U),int(b*b<=CAP)


def estimate(length,pi,w,height,d,power=1,seed=0,add=0):
    area = w*height*moment(3)
    square = w*height**2*moment(6)
    driven,variance,raw = [],[],[]
    for i in (0,1):
        cost = d*pi[i]*root(F(2)/length[1-i],i)
        b = root(square-area*area/length[i],i)
        variance.append(b)
        driven.append(cost+power*b+root(seed,i))
        raw.append(cost+root((area+length[i]*add)/2,i))
    v,_ = classify(variance)
    x,m = classify(driven)
    y,n = classify(raw)
    return area,square,v,x,y,m,n


def barriers(pi8,angles,check):
    for label,length in (("8pi",pi8),("216",[F(216)]*2)):
        for w in WIDTHS:
            for h in HEIGHTS:
                for d in range(1,5):
                    row = estimate(length,angles,w,h,d)
                    yield label,w,h,d,*row
                    a,b = row[-2:]
                    if label=="8pi" and d==1:
                        if (w,h)==(1,F(".1")):
                            check("main",a,1)
                            check("area",b,0)
                            shifted = estimate(length,angles,w,h,d,add=1)
                            check("shift_invariant",shifted[3],row[3])
                            check("shift_area_larger",int(shifted[4]>row[4]),1)
                        if (w,h)==(F(".01"),2):
                            check("thin",a,0)
                            check("thin_area",b,1)
                        if (w,h)==(1,F(".15")):
                            check("too_high",a+b,0)
                    if label=="216" and w==10:
                        if d==1 and h==F(".3"):
                            check("long1",a,1)
                        if d==3 and h==F(".03"):
                            check("long3",a,1)


def protocols(pi8,angles,check):
    o,a,b,z = (0,0),(0,1),(1,1),(1,0)
    plans = {
        "ramp":([a,b,z],0,1,1,1),
        "stir":([z,b,z],0,1,1,1),
        "together":([o,b,z],0,1,1,1),
        "again":([z,b,z,b,z],0,1,2,0),
        "overshoot":([o,(F("1.1"),1),z],0,F("1.2"),1,0),
        "seed5":([o,b,z],F(".0005"),1,1,1),
        "seed10":([o,b,z],F(".001"),1,1,0),
    }
    for name,(path,e,speed,strength,result) in plans.items():
        fx,fy = zip(*path)
        d = abs(fx[0])+sum(abs(x-y) for x,y in zip(fx,fx[1:]))
        p = fy[0]+sum(max(y-x,0) for x,y in zip(fy,fy[1:]))
        check(name+"_speed",d,speed)
        check(name+"_strength",p,strength)
        estimate_row = estimate(pi8,angles,F(1),F(".1"),d,power=p,seed=e)
        check(name,estimate_row[-2],result)
    check("uniform",estimate(pi8,angles,F(1),F(0),1,add=1)[-2],1)
    check("uniform_area",estimate(pi8,angles,F(1),F(0),1,add=1)[-1],0)
    check("first",moment(3),F(16,35))
    check("second",moment(6),F(1024,3003))


def speeds(check):
    for flux in map(F,["0","1/2","1","12/5","17/6","3","4"]):
        for m in (0,1):
            k = (m-flux)/4
            lab = F(m,2)
            relative = 2*k
            assert lab-flux/2==relative
            assert (m+1-(flux+1))/4==k and (-m+flux)/4==-k
            for j in range(1,7):
                q = F(j,4)
                radicand = q*q*(q*q+2)
                det = q*q*(q*q+2)-(2*k*q)**2
                assert radicand>0 and det==q*q*(q*q+2-relative**2)
                wave = int(6*k*k>q*q+2) if abs(k)<1 else ""
                supersonic = int(relative**2>2)
                sign = int(det>0)-int(det<0)
                yield flux,m,j,k,lab,relative,supersonic,radicand,det,sign,wave
                if m==0 and flux==F("12/5"):
                    check(f"wave{j}",wave,int(j==1))
                    check(f"gp{j}",sign,1)
                if m==0 and flux==F("17/6"):
                    check(f"fast{j}",supersonic,1)
                    check(f"finite{j}",sign,1)
                if m==0 and flux==3:
                    check(f"neutral{j}",sign,min(1,j-2))
    check("mix_mean",F(1,2**2+1**2),F(1,5))
    check("mix_dominant",int(2>1),1)
    check("mix_min",F((2-1)**2,5),F(1,5))


def run():
    cases = []
    def check(label,x,y):
        cases.append((label,x,y,int(x==y)))
    angles = pi()
    pi8 = [8*x for x in angles]
    rows = list(barriers(pi8,angles,check))
    protocols(pi8,angles,check)
    tests = list(speeds(check))
    output("barriers","L width height speed area second B12 centered12 area12 centered raw",rows)
    output("speeds","flux m index k lab relative supersonic radicand determinant sign wave",tests)
    output("controls","test actual target passed",cases)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
