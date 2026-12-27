"""279. Exact limiting pairs, including the necessary X/Y distinction."""
import csv
from fractions import Fraction as F
from itertools import permutations
from math import comb,gcd,isqrt,prod
from pathlib import Path

ROOT=Path(__file__).resolve().parent


class R:
    """Finite sums c_k sqrt(k) with positive squarefree k."""
    def __init__(self,c):
        self.c={m:F(a) for m,a in c.items() if a} if isinstance(c,dict) else ({1:F(c)} if c else {})

    def __add__(self,y):
        out=dict(self.c)
        for m,a in asr(y).c.items():
            out[m]=out.get(m,0)+a
        return R(out)

    __radd__=__add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        out={}
        for m,a in self.c.items():
            for n,b in asr(y).c.items():
                p=gcd(m,n)
                i=(m//p)*(n//p)
                out[i]=out.get(i,0)+a*b*p
        return R(out)

    __rmul__=__mul__

    def __truediv__(self,y):
        return self*F(1,y)

    def __eq__(self,y):
        return self.c==asr(y).c

    def sig(self):
        if not self.c:
            return 0
        # Bound 2^120 times the expression by outward integer root bounds.
        y=sum(a*isqrt(i<<240) for i,a in self.c.items())
        assert abs(y)>sum(map(abs,self.c.values()))
        return 1 if y>0 else -1


def asr(x):
    return x if isinstance(x,R) else R(x)


def root(x):
    a=F(x)
    if not a:
        return R(0)
    n=a.numerator*a.denominator
    assert n>0
    m,f=2,1
    while m*m<=n:
        while n%(m*m)==0:
            f*=m
            n//=m*m
        m+=1
    out=R({n:F(f,a.denominator)})
    assert out*out==a
    return out


j2=root(2)
j3=root(3)
q=root(6)/2
b=F(5,4)
B2=4*b*b
h=j2/2
k=h/2
p=root(17)/4
f=root(23)/4
L=F(1,4)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def sc(a,x):
    return a*x[0],a*x[1]


def sub(x,y):
    return add(x,sc(-1,y))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def sq(x):
    return dot(x,x)


def iw(x):
    return -x[1],x[0]


def pairs(c):
    u,v,w,z=c
    return add(u,z),sub(u,z),add(v,w),sub(v,w)


def weak(RR,U,S,V):
    return tuple(sc(F(1,2),x) for x in (add(RR,U),add(S,V),sub(S,V),sub(RR,U)))


def turns(c):
    assert [sq(x) for x in c]==[1,b*b,b*b,1]
    r,_,s,v=pairs(c)
    # y uses the imaginary part of V, x uses the real part of S.
    return tuple({1:2,-1:0,0:"tie"}[asr(2*x*x-r[1]*r[1]).sig()] for x in [s[0],v[1]])

def read(kind,d,c):
    u,v,w,z=c
    rr,U,S,V=pairs(c)
    if kind=="regular":
        return [x[0] for x in c]
    if kind=="magic":
        # Kernel (1,sqrt(2),-sqrt(2),1) for the regular rows.
        return [U[0],S[0],V[0]-j2*rr[0],sq(add((d,0),add(rr,sc(j2,V))))]
    if kind=="near":
        return [v[0],w[0],dot(u,sub((d,0),v)),dot(z,add((d,0),w))]
    assert kind=="right"
    return [rr[0],S[0],sq(U)+sq(V)+2*d*V[0],dot(U,add(V,(d,0)))]


def jacobian(kind,d,c):
    # Every map is at most quadratic. The centered difference along a
    # tangent is its exact derivative when divided by two.
    A=[]
    for i,v in enumerate(c):
        plus=list(c)
        minus=list(c)
        plus[i]=add(v,iw(v))
        minus[i]=sub(v,iw(v))
        A.append([(x-y)*F(1,2) for x,y in zip(read(kind,d,plus),read(kind,d,minus))])
    det=0
    for perm in permutations(range(4)):
        inv=sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        det+=(-1)**inv*prod(A[i][j] for i,j in enumerate(perm))
    return asr(det).sig()


def magic(d):
    s=1 if d>=0 else -1
    A=((0,1),(s*p,h),(-s*f,k),(0,-1))
    D=((0,1),(s*p,-h),(-s*f,k),(0,1))
    assert (s*(d+s*j2*(p+f))).sig()>0
    assert asr(1-(f-p)).sig()>0 and (f-p).sig()>0
    return A,D


def near(d):
    A=((0,1),(-p,h),(f,k),(0,-1))
    den=d*d+b*b
    inv=(den-2*d*f)/(den*den-4*d*d*F(23,16))
    x=d+f
    assert inv*(x*x+k*k)==1
    reflected=(-2*x*k*inv,(x*x-k*k)*inv)
    assert reflected[1].sig()>0
    D=A[:3]+(reflected,)
    naive=A[:3]+((0,1),)
    assert read("near",d,naive)[-1]-read("near",d,A)[-1]==2*k
    return A,D


def right(T):
    def sv(t):
        s=(L,root(B2-t-L*L))
        v=sc(root(t/(B2-t)),(s[1],-s[0]))
        assert sq(v)==t and sq(s)==B2-t and dot(s,v)==0
        return s,v
    A=weak((0,0),(0,2),*sv(F(0)))
    s,v=sv(T)
    D=weak((0,2),(0,0),s,v)
    x2=T*(1-L*L/(B2-T))
    assert v[0]*v[0]==x2
    d=v[0]*(4-T)/(2*x2)
    assert d.sig()>=0 and (d+v[0]).sig()>0
    assert T+2*d*v[0]==4
    moved=weak((0,0),(0,2),*sv(F(1,64)))
    assert turns(moved)==(2,2)
    assert read("right",d,moved)[-1]!=read("right",d,D)[-1]
    return d,A,D

def ortho():
    c=[comb(4,j) for j in range(5)]
    # Polynomial entries before division by (1+t²)².
    def coef(i,j,m):
        z=sum(comb(4-j,a)*comb(j,k)*(-1)**(j-k)
              for a in range(5-j) for k in range(j+1) if a+k==i and a+j-k==m)
        return root(F(c[j],c[i]))*z

    def element(i,j,t):
        return sum(coef(i,j,m)*prod([t]*m) for m in range(5))

    for t in [F(j) for j in range(5)]:
        S=2*t
        C=1-t*t
        col=[q*S*S/2,-q*S*C,(3*C*C-(1+t*t)**2)/2,q*S*C,q*S*S/2]
        assert [element(i,2,t) for i in range(5)]==col
    tm=(j3-1)*j2/2
    assert 3*(1-tm*tm)*(1-tm*tm)==(1+tm*tm)*(1+tm*tm)
    for j,v in zip([0,1,3,4],[1,j2,-j2,1]):
        assert 2*q*element(2,j,tm)==v*(1+tm*tm)*(1+tm*tm)
    for i,values in [(1,[1,-1,1,-1]),(3,[1,1,-1,-1])]:
        assert [element(i,j,1) for j in [0,1,3,4]]==[2*n for n in values]
    for i in range(5):
        for j in range(5):
            assert coef(i,j,0)==int(i==j)
            assert all(coef(i,j,k)==0 for k in range(abs(i-j)))
    assert coef(0,1,1)==-2 and coef(4,3,1)==2
    assert coef(1,2,1)==-2*q and coef(3,2,1)==2*q
    assert coef(0,2,2)==coef(4,2,2)==2*q


def save(name,rows):
    with (ROOT/name).open("w",newline="") as out:
        csv.writer(out,lineterminator="\n").writerows(rows)


def control():
    # Physical basis at the two projective roots for each target.
    for s in (-1,1):
        for c in [((0,1),(3,2),(1,-3),(2,-1)), ((1,-2),(2,2),(-1,3),(0,1))]:
            rr,U,S,V=pairs(c)
            for target in ("x","y"):
                x,y=(0,s*j2) if target=="x" else (s*j2,0)
                x2,y2=x*x,y*y
                assert x2+y2==2
                pieces=[(x2-y2,2*x*y),(-2*x,-2*y),(2*x,-2*y),(x2-y2,-2*x*y)]
                imag=sum(a*v+b*u for (a,b),(u,v) in zip(pieces,c))
                expect=-2*rr[1]-2*s*j2*S[0] if target=="x" else 2*rr[1]-2*s*j2*V[1]
                assert imag==expect
    z=b*b/2
    assert 0<z<F(8,9)<1 and 4*z*(1-z)>0
    assert 1+(-1)**1==0 and 1+(-1)**2==2
    assert 1-L*L*B2/(B2-4)**2>0 and max(2*L*L,8*L*L/(B2-4))<4

def main():
    ortho()
    control()
    checks=[("name","passed"),("column",1),("template",1),("interval",1)]
    rows=[("geometry","parameter","Ax","Ay","Dx","Dy","det_sign")]
    for kind,labels in [("regular",[0]),("magic",[-16,-1,"-1/8",0,"1/8",1,16]),
                        ("near",[0,"1/8",1,16]),("right",[4,3,1,"1/4","1/64"])]:
        for v in labels:
            tag=d=F(v)
            if kind=="right":
                d,a,z=right(tag)
            else:
                a,z=near(d) if kind=="near" else magic(d)
            assert read(kind,d,a)==read(kind,d,z)
            det=jacobian(kind,d,z)
            result=(*turns(a),*turns(z))
            expected=(2,"tie" if kind=="right" else 2,0,0)
            checks.append((f"{kind}_{tag}",int(det!=0 and result==expected)))
            rows.append((kind,tag,*result,det))
    save("limits.csv",rows)
    save("controls.csv",checks)
    print("279 limiting pairs",len(rows)-1,"misses",[tag for tag,x in checks[1:] if not x])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
