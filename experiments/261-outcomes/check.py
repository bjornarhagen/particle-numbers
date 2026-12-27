"""Study 261. Check individual contrasts from contractions along each normal."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent
X,Y,Z = ((1,0,0),(0,1,0),(0,0,1))
SECTORS = {}


def read(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


class Ring:
    """Real radical towers, with an optional final imaginary extension."""
    def __init__(self,factors):
        self.square = factors


class Part:
    def __init__(self,field,k,a,b):
        self.f,self.k,self.a,self.b = field,k,a,b

    def __neg__(self):
        return Part(self.f,self.k,-self.a,-self.b)

    def __add__(self,v):
        if isinstance(v,Part) and self.k<v.k:
            return v+self
        if isinstance(v,Part) and self.k==v.k:
            return Part(self.f,self.k,self.a+v.a,self.b+v.b)
        return Part(self.f,self.k,self.a+v,self.b)
    __radd__ = __add__

    def __sub__(self,v):
        return self+-v

    def __rsub__(self,v):
        return -self+v

    def __mul__(self,v):
        if isinstance(v,Part) and self.k<v.k:
            return v*self
        if isinstance(v,Part) and self.k==v.k:
            return Part(self.f,self.k,self.a*v.a+self.f.square[self.k]*self.b*v.b,
                        self.a*v.b+self.b*v.a)
        return Part(self.f,self.k,self.a*v,self.b*v)
    __rmul__ = __mul__

    def __truediv__(self,k):
        return self*(Q(1)/k)


def zero(x):
    return (zero(x.a) and zero(x.b)) if isinstance(x,Part) else x==0


def conjugate(x):
    if isinstance(x,Part) and x.f.square[x.k]==-1:
        return Part(x.f,x.k,x.a,-x.b)
    return x


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mv(A,n):
    return [dot(row,n) for row in A]


def triple(n,a,b):
    return sum(n[i]*(a[i-2]*b[i-1]-a[i-1]*b[i-2]) for i in range(3))


def sectors(M,n,I):
    # Recover weight in each frequency from the axial component, the
    # projection of M n onto the equator, and the full angular momentum.
    assert zero(dot(n,n)-1)
    U = [list(map(conjugate,row)) for row in M]
    total = sum(dot(u,v) for u,v in zip(M,U))
    a,b = mv(U,n),mv(M,n)
    axial = dot(a,n)*dot(b,n)
    middle = Q(3,2)*axial
    one = 2*(dot(a,b)-axial)
    two = total-middle-one
    split = -2*I*triple(n,a,b)
    momentum = -2*I*sum(triple(n,x,y) for x,y in zip(U,M))
    diff = Q(1,2)*(momentum-split)
    return middle,Q(1,2)*(one+split),Q(1,2)*(one-split),Q(1,2)*(two+diff),Q(1,2)*(two-diff)


def verify(label,index,pair,d,rad=1):
    row = SECTORS.pop((label,index))
    for k,a,b in zip(("d0","dp1","dm1","dp2","dm2"),*pair,strict=True):
        assert zero(a-b) and Q(row[k])==0,(label,index,k)
    assert d[0]*d[1]<0
    assert tuple(map(Q,(row["Dplus"],row["Dminus"])))==tuple(d)
    assert Q(row["rad"])==rad


def tilted(row):
    name = row["name"]
    z2 = Q(row["p"])
    delta = 2*z2-1
    t = (1-(delta/z2)**2)/3
    h = Q(2)+abs(t)

    def vals(x,k):
        a,b = x-1,k*x/h+1
        def d(r):
            p = (a+1-r,b)
            q = (-x/h-k-r*h,h-r*k)
            c = (-r,-t)
            wedge = lambda u,v:u[0]*v[1]-u[1]*v[0]
            return wedge(p,q)**2-wedge(c,p)**2-wedge(c,q)**2
        return a*(h-k)+b*(x/h+k+h),d(1),d(-1)

    if delta:
        x = Q(1)
        for j in range(41):
            k = -x/(2*h)-h/x
            a = vals(x,k)[0]
            _,v,w = vals(x,Q(0))
            if min(v,w)>0 and a<0 and vals(x,Q(1))[1]!=vals(x,Q(1))[2]:
                break
            x *= 2
        else:
            assert row["found"]=="0"
            return False
        mid,half = k/2,-k/2
        for i in range(1,201):
            a,v,w = vals(x,mid)
            if v*w<0:
                break
            half /= 2
            mid += half if min(a,v+w)<=0 else -half
        else:
            assert row["found"]=="0"
            return False
        k = mid
        assert min(vals(x,0)[1:])>0
    else:
        x,h,k,i,j = Q(0),Q(1),Q(1),0,0

    assert tuple(Q(row[a]) for a in ("H","X","K","bisections","doublings"))==(h,x,k,i,j)
    assert row["found"]=="1"
    d = [v*(z2*(1-z2))**2 for v in vals(x,k)[1:]]
    f = Ring([1-z2,z2,-1])
    s,c,I = (Part(f,k,Q(0),Q(1)) for k in range(3))
    U = s*c
    lam = U*x/delta if delta else Q(0)
    ell = lam+I*(lam*k/h+delta*U/z2**2)
    xx = ell*z2+2*I*t*U
    xy = s*(-x/h-k+I*h)
    yz = c*(h+I*k)
    M = ((xx,xy,1),(xy,ell-2*xx,yz),(1,yz,xx-ell))
    N = tuple(tuple(conjugate(x)*a*b for x,b in zip(r,(-1,1,1)))
              for r,a in zip(M,(-1,1,1)))
    for i,n in enumerate(((s,0,c),Y,Z,(0,Q(3,5),Q(4,5)))):
        verify(name,i,[sectors(A,n,I) for A in (M,N)],d)
    return True


def perpendicular(row):
    p = Q(row["p"])
    C = 1-2*p
    if C:
        D = 4*(C-p*p/C)
        f = Ring([1-p,p,2,1/(D*D+36*p*(1-p)),-1])
        l,m,r,w,I = (Part(f,k,Q(0),Q(1)) for k in range(5))
        S = 2*l*m
        P = -C+I*S
        phase = (D+3*I*S)*w
        axes = (Z,(l,m,0),(l,-m,0))

        def states(z):
            result = []
            for a in (1,-1):
                k = a+I*r
                q,u,v = P*k,2*m*z*P,k*C*m*z*P/p
                result.append(((1+P,q,u),(q,1-P,v),(u,v,-2)))
            return result

        pair = states(phase)
        bad = [sectors(M,axes[1],I) for M in states(1)]
        assert any(not zero(a-b) for a,b in zip(*bad))
        d = (4*C,-4*C)
        rad = 2*p*(1-p)
    else:
        I = Part(Ring([-1]),0,Q(0),Q(1))
        pair = [((1+I,q,0),(q,I,0),(0,0,-1-2*I)) for q in (1+2*I,-1+2*I)]
        d = (Q(3,4),-Q(13,4))
        rad = 1
        axes = Z,X,Y
    for M,D in zip(pair,d):
        a = (M[0][0]-M[1][1])/2
        b = M[0][1]
        c = a+M[1][1]
        def sq(x,y):
            return -((conjugate(x)*y-x*conjugate(y))*(conjugate(x)*y-x*conjugate(y)))/4
        assert zero(sq(a,b)-sq(a,c)-sq(b,c)-(D*l*m*r if C else D))
    for i,n in enumerate(axes):
        verify(row["name"],i,[sectors(M,n,I) for M in pair],d,rad)


def projected(e):
    d = -1 if e<0 else 1
    e = abs(e)
    if e:
        m = 1+e/2
        n = (m*(e-1+1/(1+e))+1)/(2*d)
        G = [((m,v,0),(v,v*v/m+1/t,1),(0,1,t))
             for t,v in ((Q(1),n),(1+e,n-d))]
    else:
        G = [((2,2+k,1),(2+k,k*k+4,2),(1,2,1)) for k in (Q(1,2),Q(-1,2))]
    contrast = ((0,d,0),(d,e,0),(0,0,-e))
    for i,j in product(range(3),repeat=2):
        assert G[0][i][j]-G[1][i][j]==contrast[i][j]
    return [g[1][2]**2-g[0][2]**2-g[0][0]*g[1][1]+g[0][1]**2 for g in G]


def coplanar(row):
    a,b = Q(row["p"]),Q(row["q"])
    A = (1,1/a,-1)
    x = (1+b*b)/2-a*b
    B = (x,-a,1-x)
    assert A[0]*B[2]!=B[0]*A[2]
    u,v,r = [h*B[2]+k*A[2] for h,k in zip(A,B)]
    i,j,k = -2*(r+u),-2*v,-2*(r-u)
    assert i*k<j*j
    e = Q(row["e"])
    assert k==-e and e==2*(1-4*B[2])
    d = projected(e)
    lost = False

    for ix,(x,y) in enumerate(((Q(1),0),(a,1),(b,1))):
        norm = x*x+y*y
        c,s = (x*x-y*y)/norm,(2*x*y)/norm
        nTn = (i*x*x+2*j*x*y+k*y*y)/norm
        def delta(z):
            return 2*dot(A,z)*dot(B,z)
        m0 = 6*delta((c/2,s/2,Q(1,2)))
        m1 = delta((-s,c,0))+nTn
        m2 = delta((-c/2,-s/2,Q(3,2)))+i+k-nTn
        lost |= nTn!=0
        verify(row["name"],ix,[(m0,m1,m1,m2,m2),(0,)*5],d)
    assert lost


def main(details):
    rows = read("controls")
    data = read("sectors")
    SECTORS.update({(r["name"],int(r["axis"])):r for r in data})
    assert len(SECTORS)==len(data)
    tests = {r["name"]:r for r in rows}
    assert len(tests)==len(rows)
    missed = 0
    for j,p in enumerate((Q(1,100),Q(1,8),Q(1,4),Q(1,3),Q(49,100),
                          Q(1,2),Q(51,100),Q(3,4),Q(99,100))):
        row = tests.pop(f"tilt{j}")
        assert Q(row["p"])==p
        found = tilted(row)
        assert int(row["control"])==int(found)
        missed += not found
    for j,p in enumerate((Q(1,100),Q(1,5),Q(1,3),Q(49,100),Q(1,2))):
        row = tests.pop(f"perp{j}")
        assert Q(row["p"])==p and row["control"]==row["found"]=="1"
        perpendicular(row)
    branches = set()
    cot = list(map(Q,"-2 -1 -1/4 0 1/4 1 2".split()))
    for j,(a,b) in enumerate(product(cot,repeat=2)):
        if not a or a==b:
            continue
        row = tests.pop(f"plane{j}")
        assert (Q(row["p"]),Q(row["q"]))==(a,b)
        assert row["control"]==row["found"]=="1"
        e = Q(row["e"])
        branches.add((e>0)-(e<0))
        coplanar(row)
    assert branches=={-1,0,1} and not tests and not SECTORS
    if details:
        print(f"261 checked {len(rows)} geometries, {len(data)} axis comparisons, "
              f"{missed} search misses")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
