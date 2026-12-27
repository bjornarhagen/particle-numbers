"""Compare one reported annular condensate with a formal one-dimensional model."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HOME = Path(__file__).resolve().parent
S = 10**24
UNIT = 10**9


def write(tag,titles,rows):
    with (HOME/(tag+".csv")).open("w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(titles.split())
        out.writerows(rows)


def bound(x):
    return x if isinstance(x,Range) else Range(x)


class Range:
    def __init__(self,a,b=None):
        self.a,self.b = F(a),F(a if b is None else b)
        assert 0<=self.a<=self.b

    def __add__(self,t):
        t = bound(t)
        return Range(self.a+t.a,self.b+t.b)

    __radd__ = __add__

    def __mul__(self,t):
        t = bound(t)
        return Range(self.a*t.a,self.b*t.b)

    __rmul__ = __mul__

    def __sub__(self,t):
        t = bound(t)
        return Range(self.a-t.b,self.b-t.a)

    def __truediv__(self,t):
        t = bound(t)
        assert t.a>0
        return Range(self.a/t.b,self.b/t.a)

    def __rtruediv__(self,t):
        return bound(t)/self

    def __lt__(self,t):
        t = bound(t)
        assert self.b<t.a or t.b<self.a
        return self.b<t.a

    def sqrt(self):
        a = isqrt(int(self.a*S*S))
        b = isqrt(int(self.b*S*S))
        return Range(F(a,S),F(b+1,S))

    def integer(self):
        v = int(self.a*UNIT)
        assert self.b*UNIT<v+1
        return v


def constants():
    def atan(n):
        total = sum(F((-1)**i,n**(2*i+1)*(2*i+1)) for i in range(24))
        return Range(total,total+F(1,49*n**49))
    pi = 16*atan(5)-4*atan(239)
    lo,hi = 0,S
    while hi-lo>1:
        k = (lo+hi)//2
        if 2*k**3<S**3:
            lo = k
        else:
            hi = k
    return pi,(Range(1)-Range(F(lo,S),F(hi,S))).sqrt()


def published():
    rows = [
        ("R","19.2","um",2,"peak_radius"),("dR",".3","um",2,"printed_uncertainty"),
        ("r","10.5","um",2,"radial_half_width"),("dr",".8","um",2,"printed_uncertainty"),
        ("z","600","Hz",2,"vertical"),("dz","5","Hz",2,"printed_uncertainty"),
        ("nu","2000","Hz",2,"approximate_chemical_potential_over_h"),
        ("spot","8","um",2,"approximate_FWHM"),("maximum","3","Hz",2,"stated_upper"),
        ("rise",".5","s",2,"ramp"),("hold",".5","s",2,"plateau"),("fall",".5","s",2,"release"),
        ("low",".50","mu0",3,"Figure_3"),("high",".57","mu0",3,"Figure_3"),
        ("effective","1.26","Hz",4,"corrected"),("factor","1.06","ratio",4,"finite_width"),
        ("beta_low","2","ratio",4,"fitted"),("beta_high","1","ratio",4,"fitted"),
    ]
    write("inputs","name value unit page meaning",rows)
    return {name:F(value) for name,value,*_ in rows}


def projection(src,check):
    pi,ratio = constants()
    cap = Range(".939").sqrt()
    check("vertical",int(src["nu"]/(src["z"]+src["dz"])>3))
    check("width",int((src["r"]-src["dr"])/(src["R"]+src["dR"])>F(".49")))
    check("duration",int(src["rise"]+src["hold"]+src["fall"]==F("1.5")))
    for label in ["nominal","corrected","nu1000","nu3000","spot4"]:
        nu = F(label[2:]) if label.startswith("nu") else src["nu"]
        spot = src["spot"]/2 if label=="spot4" else src["spot"]
        fq = src["effective"]/(1 if label=="corrected" else src["factor"])
        x = Range(2*nu/fq).sqrt()
        ell = src["R"]/x
        L = 2*pi*x
        d = spot/ell
        w = d/ratio
        sound = Range(nu*fq).sqrt()
        onset = Range(nu*fq+fq*fq/4).sqrt()
        assert Range(25)<L and w<L/2
        amp = (w*F(1024,3003)-w*w*F(16,35)**2/L).sqrt()
        half = F(49,100)*(d*L/(2*d+L)).sqrt()
        assert half<amp
        if label=="nominal":
            check("sound",int(Range(45)<sound and sound<onset))
            check("subsonic",int(Range(src["maximum"])<F(".07")*sound))
        for tag in ("low","high"):
            h = src[tag]
            fit = src["effective"]*(Range(F(1,4))+src["beta_"+tag]/(2*pi))
            if label=="nominal":
                check("fit_"+tag,int(fit<1))
                check("shape_"+tag,int(cap<half*h))
            probes = [
                ("zero",Range(0)),("fit",fit),("quantum",Range(src["effective"])),
                ("two",Range(2)),("top",Range(src["maximum"]))]
            for name,f in probes:
                phi = f/fq
                cost = phi*(pi/x).sqrt()
                bare = int(cost<cap)
                allowed = (cap-cost)/amp if bare else Range(0)
                model = int(cost+h*amp<cap)
                blocked = int(cap<cost+h*half)
                key = "_".join([label,tag,name])
                check("bare_"+key,bare)
                check("compact_"+key,model,0)
                if label=="nominal" and name=="top" and tag=="low":
                    check("weak",int(cost+F(".05")*amp<cap))
                    check("middle",int(cost+F(".10")*amp<cap),0)
                nums = [x,ell,L,d,w,sound,onset,f,phi,cost,amp*h,half*h,allowed]
                yield label,tag,name,nu,spot,fq,h,*[q.integer() for q in nums],bare,model,blocked


def main():
    controls = []
    def check(label,test,expected=1):
        controls.append((label,test,expected,int(test==expected)))
    rows = list(projection(published(),check))
    write("projection","case height probe nu spot fq A X9 ell9 L9 d9 w9 sound9 onset9 f9 phi9 "
          "drive9 B9 lower9 allowed9 bare compact blocked",rows)
    write("controls","test actual expected passed",controls)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
