"""Sufficient conditions for convergence to one uniform twist. Run python run.py 125."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
PI_LOW = F("3.141592653589793")
PI_HIGH = F("3.141592653589794")
TEST = ("study id L h d winding H protected J0 kappa barrier r R s K g_margin acute "
        "extremum U D0 second_margin second transverse converges radial_lower radial_upper")
SHOOT = "site x_lower x_upper y_lower y_upper radius2_lower radius2_upper"
CONTROL = "test quantity lower upper"


class State(NamedTuple):
    study: str
    key: str
    L: int
    h: F
    d: F
    winding: int
    H: F
    protected: bool


def data(tag):
    with (HERE/(tag+".csv")).open() as f:
        yield from csv.DictReader(f)


def sources():
    screens = {(x["id"],x["time"]):x for x in data("checkpoints115")}
    for row in data("trials115"):
        slot = screens[row["id"],row["chosen"]]
        H = F(slot["half"])+F(".0001")
        yield State("115",row["id"],int(row["L"]),F(row["h"]),F(row["d"]),int(row["box_winding"]),
                    H,int(row["verified"]))
    for study in ("119","121"):
        for row in data("trials"+study):
            yield State(study,row["case"],216,F(1,16),F(1,40),int(row["winding"]),
                        F(row["energy"])+F(row["error"]),int(row["certified"]))
    parts = {}
    for row in data("trials120"):
        q,n = int(row["q"]),int(row["n"])
        H = F(row["energy"])+F(row["error"])
        parts[row["case"]] = H,F(row["slot_energy"])+F(row["slot_error"]),n
        yield State("120",row["case"],4*n,F(1,q),F(2,5*q),int(row["winding"]),H,int(row["certified"]))
    for row in data("classes120"):
        name = row["family"]
        n,m = int(row["n"]),int(row["turns"])
        if name=="compound":
            H = 3*(parts["B"][0]+parts["T"][0]+parts["B"][1])
        elif name=="close":
            H,slot,short = parts["close"]
            H += (n-short)*slot
        else:
            labels = {"fine":["fine"],"mixed":list("BTUVZ"),"base":["B"]}[name]
            H = 3*max(parts[x][0] for x in labels)+(n-627)*parts[labels[0]][1]
        q = 16 if name=="fine" else 8
        assert abs(float(H)-float(row["H"]))<1e-12
        yield State("120-"+name,f"{n}/{m}",4*n,F(1,q),F(2,5*q),m,H,int(row["certified"]))


def root(x,up=False):
    scale = 10**16
    a,b = scale**2*x.numerator,x.denominator
    j = isqrt(a//b)
    return F(j+int(up and b*j*j<a),scale)


@lru_cache(None)
def crossing(L,m):
    # 106's explicit rational threshold. Only a lower witness at the selected t is needed.
    nu = PI_LOW*max(0,2*m-1)/L
    low = 2*nu**2
    Q = 1-nu**2
    if low>=Q:
        return low,Q,F(0),F(0)
    a,b = low,Q
    base = PI_LOW*(2*m-1)*nu*Q-L*nu**2*(2-3*nu**2)/4
    for _ in range(40):
        t = (a+b)/2
        small = L*(1-t)**2/4
        large = base+root(2*(t-low))*(Q*(1+low/t)-(t-low)/3)
        if large>small:
            b = t
        else:
            a = t
    return low,Q,t,min(small,large)


def tests(state):
    _,_,L,h,d,signed,H,ok = state
    m = abs(signed)
    assert 0<h<=1 and d>0 and H>0 and h*2*m<L
    a = 1-(d/h)**2-d*d/2
    J = H*F("1.04")
    D2 = 2*d*d*J/(a*h)
    M0 = root(1+2*root(J/h,True)+D2/4,True)+root(D2,True)/2
    eta = 1-d*d*(M0**2-1)/(2*a)
    J0 = min(J,H*(1+d*d/(2*a))/eta) if eta>0 else J
    energy = J0*(1+h*h/6)
    low,Q,t,B = crossing(L,m)
    r,R = root(low,True),root(t)
    cap = min(R,F(".8"),root(low)+(B-energy-F(".00000001"))/(root(F(2),True)*Q)) if Q>0 else F(0)
    s = F(max(0,cap*10**6//1),10**6)
    K = 2*PI_HIGH*m/L
    def g(x):
        return x*x*(1-x)*(1-h*h*(1-x)/4)
    force = g(s*s)-K*K
    if s>r:
        assert s<=R and energy+root(F(2),True)*Q*(s-root(low))<B
    acute = s>r and root(F(2))*s*s>h*K
    first = acute and force>0
    U = next((u for u in (F(1,16),F(1,8),F(1,4),F(1,2)) if g(u)>K*K),None)
    D0 = J0/L+h*J0*root(2*h*J0,True)/2
    margin = None
    if U and s:
        margin = (1-U)**2/4-D0-K*K/(2*s*s)-h*h*K**4/(2*s**6)
    second = acute and margin is not None and margin>0
    transverse = (1-K*K)*(1-(h*K)**2/2)-2*K*K
    converge = bool(ok and K<1 and transverse>0 and ((not m and energy<B) or first or second))
    lower = 1-K*K
    upper = 1-(2*PI_LOW*m/L*(1-(2*PI_LOW*m*h/L)**2/24))**2
    return (*state,J0,energy,B,r,R,s,K,force,int(acute),int(first),U,D0,margin,int(second),
            transverse,int(converge),lower,upper)


# All following interval endpoints are integers in units of 10^-32.
UNIT = 10**32


class Interval:
    def __init__(self,a,b=None):
        self.a,self.b = a,a if b is None else b

    def __add__(self,z):
        return Interval(self.a+z.a,self.b+z.b)

    def __sub__(self,z):
        return Interval(self.a-z.b,self.b-z.a)

    def __mul__(self,z):
        products = self.a*z.a,self.a*z.b,self.b*z.a,self.b*z.b
        return Interval(min(products)//UNIT,-((-max(products))//UNIT))

    def norm(self):
        return max(abs(self.a),abs(self.b))

    def endpoints(self):
        return self.a,self.b


def num(x):
    v = F(x)*UNIT
    assert v.denominator==1
    return Interval(v.numerator)


class Jet:
    """Interval value and interval partial derivatives in a and b."""
    def __init__(self,x,i=None,j=None):
        self.x,self.i,self.j = x,i or num(0),j or num(0)

    def __add__(self,w):
        return Jet(self.x+w.x,self.i+w.i,self.j+w.j)

    def __sub__(self,w):
        return Jet(self.x-w.x,self.i-w.i,self.j-w.j)

    def __mul__(self,w):
        return Jet(self.x*w.x,self.i*w.x+self.x*w.i,self.j*w.x+self.x*w.j)


def shooting(radius):
    space = Interval(-radius,radius)
    a = Jet(num(".31871118605925614")+space,num(1))
    b = Jet(num(".6130570663144829")+space,num(0),num(1))
    f = [(a,Jet(num(0))),(a*(Jet(num(1))+a*a)*Jet(num(".5")),b)]
    for j in range(1,10):
        x,y = f[-1]
        c = Jet(num(1))+x*x+y*y
        u,v = f[-2]
        if j<9:
            f.append((c*x-u,c*y-v))
    return [(x.x,y.x) for x,y in f],(y,c*x-u-u)


def synthetic():
    records = []
    def scalar(test,name,x):
        if isinstance(x,Interval):
            lo,hi = F(x.a,UNIT),F(x.b,UNIT)
        else:
            lo = hi = x
        records.append((test,name,lo,hi))
    a,b,h = F(1,5),F(4,5),F(5,2)
    for x,y in ((a,b),(b,a)):
        assert (2-h*h*(1-x*x))*x==-y
    chord = 3*a*a*b*b/(4*(a*a+b*b+a*b))
    assert chord==F(4,175)
    scalar("alternating","min_chord_squared",chord)
    scalar("alternating","turns",2)
    negative = 7*root(F(2),True)/2-F(11,2)
    assert negative<0
    scalar("unstable","quadratic_per_length_upper",negative)

    radius = UNIT//10**12
    trajectory,large = shooting(radius)
    _,center = shooting(0)
    B = [[num(t) for t in row] for row in (("-.21661426726533559","-.024660994148996248"),
                                           (".03265306587211342",".0036796939830878936"))]
    determinant = B[0][0]*B[1][1]-B[0][1]*B[1][0]
    assert determinant.a>0 or determinant.b<0
    scalar("shoot","det",determinant)
    for j,(p,q) in enumerate(B):
        x = num(int(j==0))-p*large[0].i-q*large[1].i
        y = num(int(j==1))-p*large[0].j-q*large[1].j
        correction = p*center[0].x+q*center[1].x
        assert 2*(x.norm()+y.norm())<=UNIT and 2*correction.norm()<=radius
        scalar("shoot",f"contraction{j}",F(x.norm()+y.norm(),UNIT))
        scalar("shoot",f"correction{j}",correction)
    states = []
    energy = num(0)
    for j,(x,y) in enumerate(trajectory):
        sq = x*x+y*y
        states.append((j,*x.endpoints(),*y.endpoints(),*sq.endpoints()))
        if 0<j<9:
            assert y.a>0
        if j:
            u,v = trajectory[j-1]
            assert (x*u+y*v).a>0
            energy = energy+(x-u)*(x-u)+(y-v)*(y-v)
        potential = num(1)-sq
        energy = energy+potential*potential*num(".25" if j in (0,9) else ".5")
    assert trajectory[0][0].a>0 and trajectory[-1][0].b<0
    assert states[0][-1]<states[-1][-2]
    B0 = crossing(18,1)[-1]
    assert F(energy.a,UNIT)>B0
    scalar("shoot","nodal_energy",energy)
    scalar("shoot","barrier",B0)
    return states,records


def main():
    states,control = synthetic()
    for name,header,rows in (("shooting",SHOOT,states),("controls",CONTROL,control),
                             ("tests",TEST,(tests(s) for s in sources()))):
        with (HERE/(name+".csv")).open("w",newline="") as f:
            table = csv.writer(f,lineterminator="\n")
            columns = header.split()
            table.writerow(columns)
            for row in rows:
                assert len(row)==len(columns)
                table.writerow([float(x) if name=="tests" and isinstance(x,F) else x for x in row])


if __name__=="__main__":
    main()
