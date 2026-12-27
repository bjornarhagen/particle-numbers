"""285. Exact dipole contractions, polarization amplitudes and equatorial roots."""
import csv
from fractions import Fraction as F
from itertools import product
from math import prod


class Z:
    """(a+b sqrt(d)) + i(c+e sqrt(d)) for a fixed real field per case."""
    d = 2

    def __init__(self,a=0,b=0,c=0,e=0):
        self.coeff = tuple(map(F,(a,b,c,e)))

    def __neg__(self):
        return Z(*(-v for v in self.coeff))

    def __add__(self,y):
        return Z(*(u+v for u,v in zip(self.coeff,z(y).coeff)))

    __radd__ = __add__

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return y+(-self)

    def __mul__(self,y):
        a,b,c,e = self.coeff
        f,g,h,j = z(y).coeff
        d = self.d
        return Z(a*f-c*h+d*(b*g-e*j),a*g+b*f-c*j-e*h,
                 a*h+c*f+d*(b*j+e*g),a*j+b*h+c*g+e*f)

    __rmul__ = __mul__

    def __truediv__(self,q):
        return Z(*(u/q for u in self.coeff))

    def __eq__(self,y):
        return self.coeff==z(y).coeff

    def bar(self):
        a,b,c,d = self.coeff
        return Z(a,b,-c,-d)

    def re(self):
        return Z(*self.coeff[:2])

    def im(self):
        return Z(*self.coeff[2:])

    def real(self):
        a,b,c,d = self.coeff
        assert c==d==0
        return a,b

    def rational(self):
        a,b = self.real()
        assert not b
        return a

    def sign(self):
        a,b = self.real()
        if a*b>=0:
            return int(a+b>0)-int(a+b<0)
        return int(a>0)*2-1 if a*a>self.d*b*b else int(b>0)*2-1


def z(x):
    return x if isinstance(x,Z) else Z(x)


I,R = Z(c=1),Z(b=1)
ONE = Z(1)


def norm(x):
    return z(x)*z(x).bar()


def dot(x,y):
    return sum(z(a)*b for a,b in zip(x,y,strict=True))


def bar(x):
    return tuple(z(v).bar() for v in x)


def matvec(A,x):
    return tuple(dot(row,x) for row in A)


def pair(A,x,y):
    return dot(x,matvec(A,y))


def outer(x):
    return tuple(tuple(u*v for v in bar(x)) for u in x)


def length(x):
    return dot(x,bar(x))


def power(M,u,v):
    return norm(pair(M,bar(u),bar(v)))/(length(u)*length(v)).rational()


def moment(indices):
    counts = [indices.count(j) for j in range(3)]
    if any(c%2 for c in counts):
        return F(0)
    return F(prod(prod(range(1,c,2)) for c in counts),prod(range(1,len(indices)+2,2)))


def dipole():
    # Test the two maps on a real trace-free tensor basis, then all
    # complex inputs follow by linearity. Remove common angular scales.
    for a,b in ((0,0),(1,1),(0,1),(0,2),(1,2)):
        A = [[0]*3 for _ in range(3)]
        A[a][b] = A[b][a] = 1
        if a==b:
            A[2][2] = -1
        square = 0
        for j,k in product(range(3),repeat=2):
            p = sum(A[r][s]*moment([r,s,j,k]) for r,s in product(range(3),repeat=2))
            assert 15*p==2*A[j][k]
            square += A[j][k]*p
            assert moment([j,k])*3==int(j==k)
            assert int(j==k)-moment([j,k])==F(2,3)*int(j==k)
        assert square*15==2*sum(v*v for row in A for v in row)
    # Sum path amplitudes over a complex orthonormal basis.
    h = ((1,I,0),(1,-I,0),(0,0,1))
    for j,k in product(range(3),repeat=2):
        assert sum(z(e[j]).bar()*e[k]/length(e).rational() for e in h)==int(j==k)
    legal = lambda v,k: dot(v,k)==0 and length(v)==1
    assert legal((1,0,0),(0,0,1)) and not legal((1,0,0),(1,0,0))


def marginal(A):
    return tuple(tuple(dot(a,bar(b)) for b in A) for a in A)


def M(x,y,t):
    return ((z(x),z(y)),(z(y),z(t)))


def principal(A,x,y,h):
    # x,y perpendicular with squared lengths r and s, h=sqrt(rs).
    assert dot(x,y)==0 and h*h==length(x)*length(y)
    return M(pair(A,x,x)/length(x).rational(), pair(A,x,y)*h/(h*h).rational(),
             pair(A,y,y)/length(y).rational())


def ray_count(H):
    # Parametrize the projective circle by (1,t). Make the quadratic
    # coefficient positive. The imaginary part is then affine.
    a,b,c = H[0][0],H[0][1],H[1][1]
    if c==0:
        return None
    u,v,w = a*c.bar(),2*b*c.bar(),norm(c)
    p,q = u.im(),v.im()
    if q==0:
        if p==0 and (v*v-4*w*u).sign()>=0:
            return None
        return 0
    direction = (u*q*q-v*p*q+w*p*p).sign()
    if direction==0:
        return None
    return -2*q.sign() if direction<0 else 0


XY = ((1,0),(0,1))
DIAG = ((1,1),(1,-1))
CIRC = ((1,I),(1,-I))


def counts(H,u,v):
    return tuple(power(H,r,s) for r in u for s in v)


def turn(a,b,c):
    return 2*a.sign() if (a*a-b*b-c*c).sign()>0 else 0


def current(H):
    all_values = []
    for basis in (XY,DIAG):
        a,b,c,d = counts(H,basis,CIRC)
        all_values.extend((a-b,c-d))
        assert a+b+c+d==sum(length(row) for row in H)
        for v in CIRC:
            for u in basis:
                # Dephase in the aligned circular basis plus n.
                contributions = [power(H,u,h)*norm(dot(bar(v),h))/4 for h in CIRC]
                assert sum(contributions)==power(H,u,v)
    x,y,r,t = all_values
    assert x+y==r+t
    return (x+y)/2,(x-y)/2,(r-t)/2


def real_gram(H):
    # Real analyzer settings in both arms.
    u,r,s,v = counts(H,XY,XY)
    p,q,h,j = counts(H,XY,DIAG)
    z0 = power(H,DIAG[0],DIAG[1])
    assert r==s
    # Inner products in order aa,bb,cc,ab,ac,bc.
    g = (u+v)/2-z0,z0,r,(u-v)/4,(p-q+h-j)/4,(p-q-h+j)/4
    return g


def density(H):
    # Coefficients of equal-real power at 0,2,4 as complex Laurent
    # coefficients, multiplied by ||H||² relative to conditional units.
    a,b = (H[0][0]+H[1][1])/2,(H[0][0]-H[1][1])/2
    c = H[0][1]
    f = [b/2+I*c/2,a,b/2-I*c/2]
    w = [Z() for _ in range(5)]
    for i,j in product(range(3),repeat=2):
        w[(i-j)%5] += f[i]*f[j].bar()
    assert w[3]==w[2].bar() and w[4]==w[1].bar()
    return w


def equal_gram(w,T):
    # Divide by T for conditional units and restore the same scale.
    aa = 2*w[0]-T/2
    bc_sum = T/2-aa
    return (aa,bc_sum/2+2*w[2].re(),bc_sum/2-2*w[2].re(),
            w[1].re(),-w[1].im(),-2*w[2].im())


def test_gram(H):
    T = sum(length(row) for row in H)
    a,b,c = (H[0][0]+H[1][1])/2,(H[0][0]-H[1][1])/2,H[0][1]
    actual = (norm(a),norm(b),norm(c),(a*b.bar()).re(),(a*c.bar()).re(),(b*c.bar()).re())
    assert real_gram(H)==actual==equal_gram(density(H),T)
    u,v,w,d,e,f = actual
    criterion = v*w-f*f-(u*v-d*d)-(u*w-e*e)
    return 2*int(criterion.sign()>0)


def main():
    rows,controls,errors = [],[],[]
    def record(name,value,ok=True):
        controls.append((name,value,int(ok)))
        if not ok:
            errors.append(name)

    def state(name,H,L,expected):
        T = sum(length(row) for row in H)
        assert T.sign()>0
        a,b,c = current(H)
        count = ray_count(H)
        assert count==turn(a,b,c)==turn(a*T,b*T,c*T)
        assert test_gram(H)==abs(count)
        if count!=expected:
            errors.append(name)
        fields = [f"{p} {q}" for x in (T,a,b,c) for p,q in [x.real()]]
        rows.append((name,Z.d,L,*fields,count,int(count==expected)))
        return a,b,c

    # Inversion at fifth roots. Each difference of distinct harmonics
    # permutes the roots whose sum vanishes.
    freq = (-2,-1,0,1,2)
    for i,j in product(freq,repeat=2):
        indices = sorted((i-j)*k%5 for k in range(5))
        assert indices==([0]*5 if i==j else list(range(5)))
    dipole()
    record("moments",1)
    record("five",1)
    record("longitudinal_rejected",1)

    Z.d = 3
    omega = (I*R-1)/2
    for tag,w,r,s,expected in (("cyclic",omega,1,0,-2),("reverse",omega.bar(),1,0,2),
                               ("rotated",omega,F(3,5),F(4,5),0)):
        A = ((r*r+s*s*w,r*s*(1-w),0),(r*s*(1-w),s*s+r*r*w,0),(0,0,w*w))
        assert marginal(A)==((1,0,0),(0,1,0),(0,0,1))
        H = principal(A,(1,-1,0),(1,1,-2),2*R)
        state(tag,H,3,expected)
    record("isotropic",3)

    Z.d = 2
    for orientation in (1,-1):
        i = orientation*I
        base = None
        tags = ("plus","minus") if orientation==1 else ("plus_conj","minus_conj")
        for tag,q,expected in zip(tags,(R,-R),(2*orientation,0)):
            A = ((1,i,q/2),(i,-1,-i*q/2),(q/2,-i*q/2,0))
            h = ((R/2,i*R/2,0),(R/2,-i*R/2,0),(0,0,1))
            cols = [matvec(A,bar(v)) for v in h]
            for vector,label,weight in zip(cols,(0,2,1),(2,q*R/2,q*R/2)):
                assert vector==tuple(weight*x for x in h[label])
            total = sum(length(row) for row in A)
            assert total==6
            all_data = marginal(A),[outer(v) for v in cols]
            if base is None:
                base = all_data
            assert base==all_data
            raw = counts(A,((1,0,0),(0,1,0)),((1,0,-1),(0,1,0)))
            assert sum(raw)==F(7,2)
            assert sum(raw[:2])==(ONE/2-q/7)*sum(raw)
            record("partner_"+tag," ".join(map(str,(ONE/2-q/7).real())))
            H = principal(A,(1,0,1),(0,1,0),R)
            a,b,c = state(tag,H,6,expected)
            assert a.sign()==orientation and c==0
            gap = a*orientation-b*b.sign()
            absolute = gap*gap.sign()/6
            for denominator in (512,128):
                enough = (absolute-(R+1)*8/denominator).sign()>0
                record(f"cone_{tag}_{denominator}",int(enough),enough==(denominator==512))
    record("dephased_pairs",2)

    def paired(tag,H,G,answers,frames=()):
        norm0,norm1 = [sum(length(row) for row in m) for m in (H,G)]
        left,right = [norm0+norm(m[0][0]+m[1][1]) for m in (H,G)]
        L = max(left.rational(),right.rational())
        assert left+2*((L-left)/2)==right+2*((L-right)/2)
        for t,m,answer in zip(("a","b"),(H,G),answers):
            state(tag+"_"+t,m,L,answer)
        for B,C in frames:
            assert norm0==norm1 and counts(H,B,C)==counts(G,B,C)
        if frames:
            record("settings_"+tag,len(frames))

    def elliptic(f):
        return ((1,I*f),(I*f,1))

    for j,f in enumerate((F(1,8),F(1,2),F(7,8),F(99,100))):
        B = elliptic(f)
        r = (1+f)/2
        def example(s):
            u,v = B
            return tuple(tuple((z(u[i])*u[j]+s*r*r*z(v[i])*v[j])/(1+f*f)
                               for j in range(2)) for i in range(2))
        paired(f"elliptic{j}",example(-1),example(1),(2,0),
               [(B,elliptic(t)) for t in (0,F(1,2),1)])
    paired("linear",M(I,1,I),M(I,1,-I),(0,-2),
           [(XY,V) for V in (XY,((3,4),(-4,3)),XY[::-1])])
    paired("mixed",M(2+I,1,2-I),M(2+I,1,-2-I),(0,-2),[(XY,CIRC)])
    H,G = M(5,I,-1),M(3+2*I,I,2*I-3)
    paired("circular",H,G,(2,0),[(CIRC,CIRC)])
    def swapped(H):
        return [sum(power(H,u,v)*norm(dot(bar(t),v))/4 for v in CIRC)
                for u in CIRC for t in XY+DIAG]
    assert swapped(H)==swapped(G)
    record("swapped",1)
    H,G = M(1,0,1),M(1,I,-1)
    paired("parallel",H,G,(0,2))
    assert density(H)==density(G)==[1,0,0,0,0]
    assert sum(map(length,H))==2 and sum(map(length,G))==4
    record("equal_absolute",1)
    assert current(H)==(0,0,0)
    assert ray_count(M(2,0,0)) is None
    record("nodal",1)

    for name,header,data in (
        ("states","state d L T A B C W passed",rows),
        ("controls","test value passed",controls)):
        with open(name+".csv","w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
    print("285 states",len(rows),"controls",len(controls),"misses",errors)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
