"""278 independent check. Constant angular coefficients by product quadrature."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT=Path(__file__).resolve().parent
Z=(F(0),F(0))
U=(F(1),F(0))
W=(F(0),F(1))
Q=(F(0),F(1,2))
N=[U,(2,0),W,(2,0),U]
S2=F(3,4)


def plus(*xs):
    return tuple(map(sum,zip(*xs)))


def times(*xs):
    a,b=U
    for x,y in xs:
        a,b=a*x+6*b*y,a*y+b*x
    return a,b


def sc(k,t):
    return k*t[0],k*t[1]


def read(s):
    a,b=s.split(";")
    return F(a),F(b)


def rot(t):
    # Spinors in the orthonormal basis. Also propagate their t derivatives.
    M=[]
    DM=[]
    for j in range(5):
        p=[1]
        dp=[0]
        for a,b,da,db in [(1,t,0,1)]*(4-j)+[(-t,1,-1,0)]*j:
            dp=[a*x+b*y+da*u+db*v for x,y,u,v in zip(dp+[0],[0]+dp,p+[0],[0]+p)]
            p=[a*x+b*y for x,y in zip(p+[0],[0]+p)]
        def row(v):
            return [sc(x/(times(d,d)[0]*(1+t*t)**2),times(N[j],d)) for x,d in zip(v,N)]
        M.append(row(p))
        DM.append(row(dp))
    delta=2*t/(1+t*t)
    cosine=(1-t*t)/(1+t*t)
    for j,k in product(range(5),repeat=2):
        col=[times(x,y) for x,y in zip(M[j],M[k])]
        assert plus(*col)==(U if j==k else Z)
        X=[Z,U,Q,Q,U][max(j,k)] if abs(j-k)==1 else Z
        value=plus(*(sc(2-i,x) for i,x in enumerate(col)))
        assert value==plus(sc(-delta,X),sc((2-j)*cosine*(j==k),U))
        if delta:
            ratio=[]
            for x,y in zip(M[1],M[0]):
                assert y!=Z
                ratio.append(sc(1/times(y,y)[0],times(x,y)))
            assert ratio==[sc((2*cosine-2+i)/delta,U) for i in range(5)]
            assert plus(*(times(z,w) for z,w in zip(ratio,col)))==plus(X,sc(j*cosine*(j==k)/delta,U))
        else:
            assert sc(F(1,2),DM[j][k])==sc((k>j)-(k<j),X)
            for h in range(1,5):
                c=plus(*(plus(times(DM[j][i],M[k][i]),times(M[j][i],DM[k][i])) for i in range(h)))
                assert c==sc(-2*int({k,j}=={h-1,h}),X)

def point(r):
    # w = r - 2 i r sin(phi_star), divided fields expressed by multiplying back.
    q=F(1,2)
    h=[Z,U,(-r,0)]
    k=[sc((1-q/(r*r))/3,W),(1/r,0),Z]
    re=[sc((2-4*r*r)/3,W),(-2*r,0),(-2*r*r,0)]
    im=[Z,(-4*r,0),(4*r*r,0)]
    # Real and imaginary parts of A_j from h X + k B.
    for j in range(3):
        a=plus(sc(2,h[j]),sc(-r,k[j]))
        b=sc(-2*r,k[j])
        assert plus(sc(r,a),sc(2*r*S2,b))==re[j]
        assert plus(sc(-2*r,a),sc(r,b))==im[j]
    assert r*(r+2*r)>0 and r*(r-2*r)<0
    assert (r+2*r*(-q))==0 and 4*r*r*S2>0
    # Direct constant-coefficient test of the sine chain at both sheets.
    # All powers per angle have degree at most two, so use four equally spaced values.
    cs=[(1,0),(0,1),(-1,0),(0,-1)]
    signed=[]
    for e in [1,-1]:
        total=F(0)
        for (x,y),(u,v),(c,d) in product(cs,repeat=3):
            # sin(theta_2-phi) = -y/2-e*x*sin(phi_star), only the odd term survives.
            total+=(-e*x)*(v*x-u*y)*(d*u-c*v)*(-c)
        signed.append(r*r*total/64)
    assert signed==[-r*r/8,r*r/8]
    assert sum(signed)==0 and signed[0]-signed[1]==-r*r/4
    assert sum(x for x,y in cs)==sum(y for x,y in cs)==0
    assert sum((-1)**j for j in range(2))==0 and S2
    return h,k


def parts(r,l,h,k):
    # Derivative vectors after projection. Second component in each pair is
    # the sine column divided by sin(phi_star). Use row order 1,2,3,4.
    out=[]
    for j in range(3):
        A=[Z]*4
        A[0]=sc(-1,h[j])
        A[j+1]=U
        B=[Z]*4
        B[j]=Q if j!=2 else U
        if j<2:
            B[j+2]=Q if j==0 else U
        B[j+1]=sc(j+2,l)
        B[0]=plus(B[0],sc(-1,k[j]))
        def project(t):
            return [plus(t[0],t[2],sc(-r,t[3]))]+t[1:]
        out.append((project([plus(x,sc(-r/2,y)) for x,y in zip(A,B)]),
                    project([sc(r,y) for y in B])))
    return out

def volume(cols,r,T):
    # Four equally spaced angles per variable yield the full cubic integral.
    # A degree-four factor would leave a derivative alone in another angle,
    # hence integrates to zero even on this grid.
    accum=[Z]*7
    for bits in product([0,1],repeat=3):
        # At angle pi*bit/2, evaluate derivative columns first.
        # Angles displaced by pi use the signs below.
        a,b,c=[[sc((-1)**s,v[1-s][j]) for j in [0,1,3]]
               for s,v in zip(bits,cols)]
        det=plus(*(sc(d,times(a[i],b[(i+d)%3],c[(i-d)%3])) for i in range(3) for d in [-1,1]))
        shift=3-sum(bits)
        for signs in product([-1,1],repeat=3):
            u,v=Z,Z
            for k,e in enumerate(signs):
                z=cols[k][bits[k]]
                value=sc(e,plus(z[2],sc(T,z[1])))
                if bits[k]:
                    v=plus(v,value)
                else:
                    u=plus(u,value)
            weights=(times(u,u,u),sc(3,times(u,u,v)),sc(3,times(u,v,v)),times(v,v,v))
            for j,w in enumerate(weights,shift):
                accum[j]=plus(accum[j],sc(signs[0]*signs[1]*signs[2],times(w,det)))
    assert all(x==Z for x in accum[::2])
    # Divide by sin(phi_star)^3 before subtracting the two sheet contributions.
    def sheet(e):
        return sc(F(1,3*64),plus(*(sc(e*S2**(j-1),x) for j,x in enumerate(accum[1::2]))))
    plus_val,minus_val=sheet(1),sheet(-1)
    assert plus(plus_val,minus_val)==Z
    return sc(F(2)/(r**3),plus(plus_val,sc(-1,minus_val)))


def records(name):
    with (ROOT/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main(details):
    controls={r["name"]:int(r["passed"]) for r in records("controls")}
    rows=records("planes")
    saved={(F(z["r"]),read(z["l"])):(read(z["probe3"]),read(z["probe23"])) for z in rows}
    assert len(saved)==len(rows)==35 and len(controls)==len(records("controls"))==18
    rot(F(0))
    for e,n in product([1,-1],[1,2,8,64]):
        t=F(e,n)
        rot(t)
        assert controls.pop("rotation_"+str(t))==1
    for r in map(F,["1/8","1/2","1","2","8"]):
        h,k=point(r)
        assert controls.pop("geometry_"+str(r))==1
        A=sc((2+F(1,2)/(r*r))/3,W)
        b0=(r+1/r)/3
        labels=[(F(j),F(0)) for j in [-3,-1,0,1,3]]+[(b0,F(0)),plus((b0,0),sc(F(-1,3),A))]
        blind=[False,False]
        for l in labels:
            columns=parts(r,l,h,k)
            vals=tuple(volume(columns,r,t) for t in [0,1])
            assert vals==saved.pop((r,l))
            first=times(Q,plus((r+1/r,0),sc(-3,l)))
            assert vals==(first,plus(first,sc(-1,times(A,Q))))
            for i,v in enumerate(vals):
                blind[i]|=(v==Z)
        assert controls.pop("individual_blind_"+str(r))==int(all(blind))
        if details:
            print("278 replay r",r,"single-probe failures",blind)
    assert not saved and not controls
    print("278 verified 35 tilt pairs and 18 controls")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    main(cli.parse_args().details)
