"""Change in imaginary-peak criterion under a preliminary pulse. Run python run.py 212."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
SRC = HERE/"imaginary199.py"
LIB = runpy.run_path(str(SRC if SRC.is_file() else HERE.parent/"199-imaginary"/"imaginary.py"))
S = 2**72
T = F("4.8707084490")
GAP = F("2e-10")
TRIALS = (1,16,128)
TERMS = ("P","I","M","X","Z","L","R")
SOURCES = {"steps":"156-persist","constants":"196-cap","nodes":"183-slips"}


def read(tag):
    csv.field_size_limit(10**6)
    path = HERE/(tag+".csv")
    if not path.exists():
        path = HERE.parent/SOURCES[tag]/path.name
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(tag,fields,rows):
    with (HERE/(tag+".csv")).open("w",newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


class I:
    """Outward intervals in units of 2⁻⁷²."""
    def __init__(self,a,b):
        assert type(a)==type(b)==int and a<=b
        self.lo,self.hi = a,b

    def __add__(self,x):
        return I(self.lo+x.lo,self.hi+x.hi)

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,x):
        return self+-x

    def __mul__(self,x):
        q = (self.lo*x.lo,self.lo*x.hi,self.hi*x.lo,self.hi*x.hi)
        return I(min(q)//S,-(-max(q)//S))

    def __truediv__(self,x):
        assert x.lo*x.hi>0
        return self*I((S*S)//x.hi,-((-S*S)//x.lo))

    def square(self):
        p = self*self
        return I(max(0,p.lo),p.hi)

    def root(self):
        assert self.lo>=0
        return I(isqrt(self.lo*S),1+isqrt(self.hi*S-1) if self.hi else 0)


def grid(x,y=None):
    if y is None:
        y = x
    return I(x*S//1,-(-y*S//1))


def damping(t,degree):
    # Sum the alternating Taylor series for exp(−t/4) by Horner.
    v = F(1)
    for k in range(degree,0,-1):
        v = 1-t*v/(4*k)
    return v


def ray(m,steps):
    z = grid(0)
    p,i,v,x,w,h,r = (z,)*7
    for j,step in enumerate(steps[:78]):
        assert int(step["step"])==j+1
        numbers = list(map(int,step["coefficients"].split()))
        assert len(numbers)==257*17
        data = [numbers[k:k+257] for k in range(0,len(numbers),257)]
        left = F(j,16)
        dt = (min(T,F(j+1,16))-left)/m
        def allowance(dx):
            M,D,_,mx,_ = LIB["moments"](data,dx)
            error = F("1e-10") if dx else F("1.3e-13")
            return error+(dt/2+GAP)*D+GAP*mx+M/2**42+F(1,2**47)

        e,f = allowance(0),allowance(1)
        for k in range(m):
            mid = left+(2*k+1)*dt/2
            top = dt+(GAP if j==77 and k==m-1 else 0)
            width,span = grid(dt,top),grid(0,top)
            assert 0<=mid-dt/2 and mid-dt/2+top<=T+GAP<5
            loss = grid(damping(mid-dt/2+top,21),damping(mid-dt/2,20))
            sigma = 16*(mid-left)
            coords,slopes = LIB["values"](data,LIB["time_basis"](sigma),
                                            LIB["trig"]((T-mid)/4),False)
            def around(u,err):
                center = F(u,2**48)
                return grid(center-err,center+err)
            a,b = [around(t,e) for t in coords]
            ax,bx = [around(t,f) for t in slopes]
            A,B = a.square(),b.square()
            J = grid(-2)*a*b
            Q = grid(F(17,16))-A-grid(3)*B
            R = grid(F(17,16))-grid(3)*A-B
            xx = grid(-2)*(a*bx+b*ax)
            pm,im = p+span*J,i+span*Q
            h = h+width*(R*pm+J*im)
            w = w+width*((B-A)*pm)
            p,i = p+width*J,i+width*Q
            x,v,r = x+width*xx,v+width*(loss*a),r+width*R
        yield [p,i,v,x,w,h,r]


def constants():
    tests = {row["test"]:row for row in read("nodes")}
    assert all(int(r["passed"]) for r in tests.values())
    constants = {row["item"]:row for row in read("constants")}
    def pair(r):
        return grid(F(r["lower"]),F(r["upper"]))
    s,k,v = [pair(tests[key]) for key in ("slope","curvature","velocity")]
    d = pair(constants["d"])
    assert v.hi<0 and k.hi<0<s.lo and d.lo>0
    return s,k,d


def classify(m,terms,params):
    p,i,M,X,Z,L,r = terms
    s,k,d = params
    one,two = grid(1),grid(2)
    out = dict(zip(TERMS,terms,strict=True))
    controls = []
    def test(tag,res):
        sign = int(res.lo>0)-int(res.hi<0)
        controls.append((m,tag,res.lo,res.hi,sign))

    L2 = p*i+two*Z
    test("L_minus_PI_2Z",L-L2)
    assert (L-L2).lo<=0<=(L-L2).hi
    if p.hi>=0 or i.hi>=0:
        return out,controls
    a = two*k/p-s
    out["r0"] = a
    if a.lo<=0:
        return out,controls
    y = a+(a.square()+s.square()).root()
    out.update(y=y,critical=y/d)
    ds,dk = -d*i/two,-d*(L/grid(4)+X/two)
    slope = (one-s/y)*ds
    curvature = -two*dk/p
    motion = two*k*M/p.square()
    direct = slope+curvature+motion
    reduced = d*s*i/(two*y)+d*(Z+X)/p+motion
    common = I(max(direct.lo,reduced.lo),min(direct.hi,reduced.hi))
    out.update(ds=ds,dk=dk,dP=M,direct=direct,reduced=reduced,intersection=common)
    test("plus",common)
    test("minus",-common)
    test("margin",common.square()-grid(F(1,10000)))
    test("no_k",slope+motion)
    test("no_P",slope+curvature)
    test("no_Jx",slope+d*L/(two*p)+motion)
    for n,tag in [(-1,"below"),(0,"at"),(1,"above")]:
        z = y+d*grid(F(n,100))
        gap = (z.square()-s.square())/(two*z)-a
        if n==0:
            assert gap.lo<=0<=gap.hi
        test(tag,gap)
    return out,controls


def run():
    params = constants()
    steps = [row for row in read("steps") if row["id"]=="2"]
    assert len(steps)==208
    prefix,limits,checks = [],[],[]
    for m in TRIALS:
        for j,terms in enumerate(ray(m,steps),1):
            prefix.append((m,j,*(v for z in terms for v in (z.lo,z.hi))))
        output,tests = classify(m,terms,params)
        limits.extend((m,k,z.lo,z.hi) for k,z in output.items())
        checks.extend(tests)
    labels = " ".join(name+suffix for name in TERMS for suffix in ("lo","hi"))
    save("rays","slabs step "+labels,prefix)
    save("limits","slabs item lower upper",limits)
    save("controls","slabs test lower upper sign",checks)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
