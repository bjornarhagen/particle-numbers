"""278. Exact coefficients of two oriented volumes for oblique first axes."""
import csv
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent


class R(NamedTuple):
    """a+b sqrt(6). Denominators in calculations are rational."""
    a: F = F(0)
    b: F = F(0)

    def __add__(self, other):
        y = asr(other)
        return R(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return R(-self.a,-self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = asr(other)
        return R(self.a*y.a+6*self.b*y.b,self.a*y.b+self.b*y.a)

    __rmul__ = __mul__

    def __truediv__(self, num):
        return self * F(1,num)

    def show(self):
        return f"{self.a};{self.b}"


def asr(x):
    return x if isinstance(x,R) else R(F(x))


Q = R(F(0), F(1,2))
ZERO = R()
COS = F(-1,2)
SIN2 = F(3,4)
RADII = [F(1,8),F(1,2), F(1),F(2),F(8)]
C = [comb(4,j) for j in range(5)]


def rotation(t):
    def entry(i,j):
        return sum(comb(j,k)*comb(4-j,i-k)*(-t)**(j-k)*t**(i-k)
                   for k in range(min(i,j)+1)) / (1+t*t)**2
    # M/(1+t²)^2 before the metric change to orthonormal coordinates.
    B = [[entry(i,j) for j in range(5)] for i in range(5)]
    delta,cosine = 2*t/(1+t*t), (1-t*t)/(1+t*t)
    for i,row in enumerate(B):
        assert row[0] and 2*row[1]/row[0]==(2*cosine-(2-i))/delta
    for j,k in product(range(5),repeat=2):
        # Conjugate the desired relations by the same diagonal metric matrix.
        v = [C[j]*row[j]*row[k]/C[i] for i,row in enumerate(B)]
        L = sum((2-i)*u for i,u in enumerate(v))
        X = F(k,2) if j==k-1 else F(4-k,2) if j==k+1 else 0
        assert sum(v)==int(j==k)
        assert L==(2-k)*cosine*(j==k)-delta*X
        qr = sum(2*u*row[1]/row[0] for u,row in zip(v,B))
        assert qr==k*cosine*(j==k)/delta+X


def derivative():
    # d/dtau at zero, in monomial coordinates. For an unordered pair of
    # columns form the coefficient in the sum over all rows below k.
    def db(i,j):
        return F(4-j,2) if i==j+1 else F(-j,2) if i==j-1 else F(0)
    for j,k in product(range(5),repeat=2):
        assert db(j,k)*C[k]+db(k,j)*C[j]==0
        if j==k+1:
            assert db(j,k)>0 and db(j,k)**2*C[k]/C[j]==F(j*(5-j),4)
    for k in range(1,5):
        for j in range(5):
            for m in range(j+1,5):
                s=sum((db(i,j)*(m==i)+db(i,m)*(j==i))/C[i] for i in range(k))
                if (j,m)==(k-1,k):
                    assert s<0 and s*s*C[j]*C[m]==F(k*(5-k),4)
                else:
                    assert not s

# Complex numbers expressed using 1, i sin(phi_star).
def cmul(x,y):
    return x[0]*y[0]-SIN2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def conjugate(x):
    return x[0],-x[1]


def geometry(r):
    # Set s=1, c=r by homogeneity. w=c+iY at the top sheet.
    w=(r,-2*r)
    phase=(COS,F(1))
    assert tuple(a+2*r*b for a,b in zip(w,phase))==(0,0)
    norm=cmul(w,conjugate(w))[0]
    assert norm==4*r*r and r-2*r<0<r+2*r
    assert 4*r*r*SIN2>0
    # Full zeroth and first columns, coefficients of the restricted polynomial.
    for angle in [(F(1),F(0)),(F(-1),F(0)),phase,conjugate(phase)]:
        for y in [F(0),F(1),F(-1)]:
            z=(r,y)
            z2=cmul(z,z)
            one=cmul(z,angle)
            assert cmul(z, tuple(a+2*r*b for a,b in zip(z,angle)))==tuple(
                a+2*r*b for a,b in zip(z2,one))
    weak=[(Q*2*(2-norm)/3,ZERO),tuple(-2*x for x in conjugate(w)),
          cmul(conjugate(w),conjugate(w))]
    coeff=[]
    for f in weak:
        u,v=(asr(a)/norm for a in cmul(f,conjugate(w)))
        # h X + k B = (u*cos(theta) - v*sin(phi_star)*sin(theta))/2.
        k=-v/(2*r)
        h=u/2-k*r*COS
        coeff.append((h,k))
    assert coeff==[(ZERO,2*Q*(1-F(1,2)/(r*r))/3),
                   (asr(1),asr(1/r)),(asr(-r), ZERO)]
    return coeff


def det(x,y,z):
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3]) for i in range(3))


def chart(r,tilt,adjust):
    # p and d/sin(phi_star) in the new basis. Include the moving-sheet terms.
    cols=[]
    for j,(h,k) in enumerate(adjust,2):
        def project(x,b):
            a=[ZERO for _ in range(4)]
            a[j-1]+=x+b*tilt*j
            a[0]-=h*x+k*b
            a[j-2]+=b*(Q if j<=3 else 1)
            if j!=4:
                a[j]+=b*(Q if j==2 else 1)
            a[0]+=a[2]-r*a[3]
            return a
        cols.append((project(1,r*COS),project(0,r)))
    def volume(include2):
        def L(z):
            return z[2]+include2*z[1]
        W=[[(L(p)*d[i]-L(d)*p[i])/r for i in [0,1,3]] for p,d in cols]
        value=det(*W)
        bottom=det(*[[-v for v in z] for z in W])
        assert bottom==-value and bottom+value==ZERO
        return (value-bottom)/2
    return volume(0),volume(1)

def near(r):
    # Integrate sin(2-1) sin(3-2) sin(4-3) cos(4) by orientations.
    total=F(0)
    for j,k,m,h in product([-1,1],repeat=4):
        if j==k==m==-h:
            # Three sine denominators give i/8, then cosine 1/2.
            total+=F(j*k*m*j,16)
    assert total==F(1,8)
    # Units of sin(phi_star). Boundary motion cancels sin(phi_star) in the integrand.
    top=-r*r*total
    lower=-top
    assert top-lower==-r*r/4 and top+lower==0
    assert not any(m==0 for m in [-1,1])
    assert SIN2>0 and (1+(-1)**1)==0


def save(name,rows):
    with (ROOT/name).open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerows(rows)


def main():
    planes=[("r","l","probe3","probe23")]
    controls=[("name","passed")]
    derivative()
    for t in (F(n,d) for n,d in product([-1,1],[1,2,8,64])):
        rotation(t)
        controls.append((f"rotation_{t}",1))
    for r in RADII:
        columns=geometry(r)
        near(r)
        controls.append((f"geometry_{r}",1))
        A=Q*2*(2+F(1,2)/(r*r))/3
        for l in map(asr,[-3,-1,0,1,3,(r+1/r)/3,(r+1/r-A)/3]):
            a,b=chart(r,l,columns)
            B=3*l-r-1/r
            assert a==-Q*B and b==-Q*(A+B)
            assert a-b==asr(2+F(1,2)/(r*r))
            planes.append((r,l.show(),a.show(),b.show()))
        controls.append((f"individual_blind_{r}",int(planes[-1][3]==planes[-2][2]=="0;0")))
    save("planes.csv",planes)
    save("controls.csv",controls)
    print("278 planes",len(planes)-1,"misses",[k for k,v in controls[1:] if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
