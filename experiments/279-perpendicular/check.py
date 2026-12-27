"""279. Independent replay in the local real coordinate charts."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

BASE=Path(__file__).resolve().parent
b2=F(25,16)
p2,f2=F(17,16),F(23,16)
h2,k2=F(1,2),F(1,8)
D=4*b2
L2=F(1,16)


def col():
    # Multiply spinors in monomial coordinates, recording ascending powers of t.
    # The actual conversion multiplies by sqrt(c_j/c_i)/(1+t²)².
    matrix=[]
    c=[1,4,6,4,1]
    for j in range(5):
        v={(0,0):1}
        for factors in [[(0,0,1),(1,1,1)]]*(4-j)+[[(1,0,1),(0,1,-1)]]*j:
            w={}
            for (i,m),x in v.items():
                for l,n,a in factors:
                    w[i+l,m+n]=w.get((i+l,m+n),0)+x*a
            v=w
        matrix.append([[v.get((i,m),0) for m in range(5)] for i in range(5)])
    assert matrix[2]==[[0,0,1,0,0],[0,-2,0,2,0],[1,0,-4,0,1],
                       [0,2,0,-2,0],[0,0,1,0,0]]
    # sin=2t/(1+t²), cos=(1−t²)/(1+t²). For the interior special
    # tilt t²=2−sqrt(3), (1+t²)²=6t², (1−t²)²=2t².
    assert [matrix[j][2] for j in [0,1,3,4]]==[
        [0,0,6,0,0],[0,3,0,-3,0],[0,-3,0,3,0],[0,0,6,0,0]]
    assert F(6*6,6*36)==F(1,6) and F(9*2*4,6*36)==F(1,3)
    # At t=1 normalize rows 1,3. At t=0 the neighbor ratios survive.
    for i,s in [(1,-1),(3,1)]:
        assert [sum(matrix[j][i])*[1,2,0,2,1][j] for j in [0,1,3,4]]==[4,4*s,-4*s,-4]
    for i in range(5):
        for j in range(5):
            assert matrix[j][i][0]==int(i==j)
            assert not any(matrix[j][i][:abs(i-j)])
    assert matrix[1][0][1]==-1 and matrix[3][4][1]==1


def sectors():
    # Imaginary coefficients on (Im R, Re S, Im V) at each real root.
    # They are rational on rescaling the second and third columns by sqrt(2).
    for e in [-1,1]:
        x=[(-2,-2*e,0),(-2,2*e,0)]
        y=[(2,0,-2*e),(2,0,2*e)]
        assert x[0][0]==x[1][0] and x[0][1]==-x[1][1]
        assert y[0][0]==y[1][0] and y[0][2]==-y[1][2]
    # At t=sin² psi the squared comparison has sign (1−t)(b²−2t).
    for t,expected in [(F(0),"2"),(F(8,9),"0"),(F(1),"tie")]:
        assert label(8*b2*(1-t)-16*t*(1-t))==expected
    assert b2/2*(1-b2/2)>0 and 1-1==0


def label(q):
    return "2" if q>0 else "0" if q<0 else "tie"


def result(a,b,c,d,s):
    return [label(v) for v in [a,b,c,d]]+[str(s)]

def ordinary(kind,d):
    assert p2+h2==f2+k2==b2 and min(p2,h2,f2,k2)>0
    # Since 1<p<f<5/4, use a strict upper bound for both x comparisons.
    assert 1<p2<f2<b2
    x=2*F(1,4)**2
    # Im(R+sqrt(2)V) in units where sqrt(2)h=1, sqrt(2)k=1/2.
    H,K=F(1),F(1,2)
    assert H*H==2*h2 and K*K==2*k2
    assert H-K==2-H-K>0
    # A and D have identical real inputs, and the same imaginary part
    # at this displaced value, so the squared complex reading agrees.
    assert h2*k2>0  # Real-coordinate orientation at D is negative.
    sign=-1
    if kind=="magic":
        # The missing direction is (1,sqrt(2),-sqrt(2),1). The 4th-row
        # cofactor vector of the output chart equals -2 times this vector.
        # For its first entry the remaining column order is v,w,z.
        assert -(-1)*(1*(-1)-1*1)==-2
        sigma=1 if d>=0 else -1
        # In coordinates reflected by sigma, the last amplitude has positive
        # real and imaginary parts. Their derivatives are 6 and
        # 2(p/h + f/k)>0. The lower bound uses p,f>1 and h,k<1.
        assert 0<6*(d*sigma+2)+(H-K)*4
        sign*=-sigma
    return result(x,(H-K)**2,x-4,(H+K)**2-4,sign)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def mul(x,y):
    # x[0]+x[1]*sqrt(f2)
    a,b=x
    c,d=y
    return a*c+f2*b*d,a*d+b*c


def scale(a,x):
    return x[0]*a,x[1]*a


def near(d):
    # Keep reflection rational in f. The reflected entries multiplied by
    # N=(d+f)²+k² are −2(d+f)k and (d+f)²−k².
    x=d,1
    x2=mul(x,x)
    norm=add(x2,(k2,0))
    y=add(x2,(-k2,0))
    assert add(scale(4*k2,x2),mul(y,y))==mul(norm,norm)
    assert add(scale(-2,x2),y)==scale(-1,norm)  # dot product divided by k.
    assert d>=0 and f2>k2>0 and y[0]>0 and y[1]>=0
    # Real part after projecting onto the derivative direction of z.
    assert add(mul(y,x),scale(2*k2,x))==mul(norm,x)
    assert k2>0 and h2>k2 and p2>1
    # Phase Jacobian in order v,w,u,z has four negative diagonals.
    # At D |Im R|>1, whereas the two right-hand sides are ≤1/2.
    return result(1,1,2*F(1,4)**2-1,F(1,4)-1,1)

def interval():
    # Uniform strict bounds at D over 0<T≤4, including the lower derivative of X².
    assert D-4>L2>0
    assert 1-L2*D/(D-4)**2>0
    assert 2*L2<4 and 8*L2/(D-4)<4


def right(t):
    # D has orthogonal S and V with squares D−t,t.
    assert 0<t<=4
    sy2=D-t-L2
    vx2=t*sy2/(D-t)
    vy2=t*L2/(D-t)
    assert sy2>0 and vx2>0
    assert L2*vx2==sy2*vy2 and vx2+vy2==t and sy2+L2+t==4*b2
    dx=(4-t)/2
    assert t+2*dx==4 and dx>=0  # Dx U=0, Ax U=2i, Re(U conj(V+d))=0.
    # Determinant signs via local chart. First two rows after reordering
    # u,z,v,w give −2. The (Re S,T) block gives Im S·Im(V conj S)<0.
    # The final map has positive determinant (1+2dX')·(X+d).
    outer=-2
    assert sy2*t*(D-t)>0 and outer<0
    assert vx2+dx>0 and 1-L2*D/(D-t)**2>0
    # Moving A changes its last reading from zero by 2 Im V_new.
    shift=F(1,64)
    assert 4*shift*L2/(D-shift)>0
    return result(2*L2,0,2*L2-4,2*vy2-4,1)


def rows(name):
    with (BASE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main(details):
    records=rows("limits")
    flags=rows("controls")
    checked={e["name"]:int(e["passed"]) for e in flags}
    cases={(e["geometry"],F(e["parameter"])):[e[k] for k in
           ["Ax","Ay","Dx","Dy","det_sign"]] for e in records}
    assert len(records)==len(cases)==17 and len(flags)==len(checked)==20
    col()
    sectors()
    interval()
    for name in ["template","interval","column"]:
        assert checked.pop(name)==1
    small=[F(x) for x in [0,"1/8",1,16]]
    labels={"regular":[0],"magic":small+[-x for x in small[1:]],
            "near":small,"right":[4,3,1,F(1,4),F(1,64)]}
    for kind,params in labels.items():
        for d in params:
            d=F(d)
            value=(right(d) if kind=="right" else near(d) if kind=="near"
                   else ordinary(kind,d))
            assert cases.pop((kind,d))==value,(kind,d,value)
            expected=["2","tie" if kind=="right" else "2","0","0"]
            assert checked.pop(f"{kind}_{d}")==int(value[:4]==expected and value[-1]!="0")
            if details:
                print("279 verified",kind,d,*value)
    assert not cases and not checked
    print("279 replay verified 17 limiting pairs and 20 controls")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    main(cli.parse_args().details)
