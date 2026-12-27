"""Study 261. Exact projection onto the five spherical modes."""
import csv
from fractions import Fraction as F
from itertools import product


class Number:
    """Sparse products of i and positive radicals with rational coefficients."""
    roots = {1:F(-1)}

    def __init__(self,x=0):
        self.data = x if isinstance(x,dict) else ({0:F(x)} if x else {})

    def __add__(self,b):
        d = self.data.copy()
        for k,v in num(b).data.items():
            d[k] = d.get(k,0)+v
            if not d[k]:
                del d[k]
        return Number(d)

    __radd__ = __add__

    def __neg__(self):
        return Number({k:-v for k,v in self.data.items()})

    def __sub__(self,b):
        return self+-b

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        d = {}
        for i,x in self.data.items():
            for j,y in num(b).data.items():
                z = x*y
                repeated = i&j
                while repeated:
                    bit = repeated & -repeated
                    z *= self.roots[bit]
                    repeated -= bit
                d[i^j] = d.get(i^j,0)+z
        return Number({k:v for k,v in d.items() if v})

    __rmul__ = __mul__

    def __truediv__(self,b):
        return self*(F(1)/b)

    def conj(self):
        return Number({k:(-v if k&1 else v) for k,v in self.data.items()})

    def extract(self,index=0):
        assert not set(self.data)-{index},self.data
        return self.data.get(index,F(0))


def num(x):
    return x if isinstance(x,Number) else Number(x)


I = Number({1:F(1)})
XAX,YAX,ZAX = (1,0,0),(0,1,0),(0,0,1)
UNIT = XAX,YAX,ZAX
CASES,TESTS = [],[]


def radical(x):
    x = F(x)
    assert x>0
    bit = 1<<len(Number.roots)
    Number.roots[bit] = x
    return Number({bit:F(1)})


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def norm(z):
    return num(z).conj()*z


def bracket(a,b):
    v = num(a).conj()*b
    return -I*(v-v.conj())/2


def matrix(p,q,r,u,v):
    return ((p+r,q,u),(q,r-p,v),(u,v,-2*r))


def components(M,frame):
    def f(e,g):
        return dot(e,tuple(dot(row,g) for row in M))
    a,b,n = frame
    return ((num(f(a,a))-f(b,b))/2,f(a,b),-num(f(n,n))/2,f(a,n),f(b,n))


def amplitudes(M,frame):
    p,q,r,u,v = components(M,frame)
    return [r,u-I*v,u+I*v,p-I*q,p+I*q]


def disc(M,frame):
    p,q,r,_,_ = components(M,frame)
    return bracket(p,q)*bracket(p,q)-bracket(r,p)*bracket(r,p)-bracket(r,q)*bracket(r,q)


def matches(pair,frame):
    left,right = [amplitudes(M,frame) for M in pair]
    return [k*(norm(a)-norm(b)) for k,a,b in zip((6,1,1,1,1),left,right)]


def note(name,p,q="",H="",X="",K="",steps="",doublings="",e="",test=True,found=True):
    TESTS.append(dict(name=name,p=p,q=q,H=H,X=X,K=K,bisections=steps,
                      doublings=doublings,e=e,control=int(test),found=int(found)))


def record(name,axis,gaps,d1,d2,rad=1):
    values = [num(z).extract() for z in gaps]
    assert len(values)==5 and not any(values) and d1*d2<0
    CASES.append(dict(name=name,axis=axis,d0=values[0],dp1=values[1],dm1=values[2],
                      dp2=values[3],dm2=values[4],Dplus=d1,Dminus=d2,rad=rad))


def signs(t,H,x,k):
    a = x*(H+1/H+k*k/H)+k*(2+x*x/H**2)
    d = [a*a-(k*(1-t)-t*x/H-s*H*(1+t))**2-(t*x-s*(1+k*x/H+t))**2
         for s in (1,-1)]
    return a,d


def search(t):
    H = 2+abs(t)
    for j in range(41):
        x = F(2**j)
        lo = -(2+x*x/H**2)*H/(2*x)
        if (min(signs(t,H,x,0)[1])>0 and H*(1-t*t)+t*x*x/H
                and signs(t,H,x,lo)[0]<0):
            break
    else:
        return None
    hi = F(0)
    for i in range(1,201):
        k = (lo+hi)/2
        a,(left,right) = signs(t,H,x,k)
        if left*right<0:
            return H,x,k,i,j
        if a<=0 or left+right<=0:
            lo = k
        else:
            hi = k
    return None


def tilt(name,p):
    Number.roots = {1:F(-1)}
    s,c = radical(1-p),radical(p)
    delta,U = 2*p-1,s*c
    t = (p*p-delta**2)/(3*p*p)
    result = search(t) if delta else (F(1),F(0),F(1),0,0)
    if not result:
        note(name,p,test=False,found=False)
        return
    H,x,k,i,j = result

    def build(K):
        lam = U*x/delta if delta else Number()
        ell = lam+I*(K*lam/H+delta*U/(p*p))
        a = p*ell+2*I*t*U
        b = ell-2*a
        xy = s*(-x/H-K+I*H)
        yz = c*(H+I*K)
        M = ((a,xy,1),(xy,b,yz),(1,yz,-a-b))
        mirror = tuple(tuple(num(z).conj()*(-1 if (i==0)!=(j==0) else 1)
                             for j,z in enumerate(row)) for i,row in enumerate(M))
        return M,mirror

    pair = build(k)
    target = (c,0,-s),YAX,(s,0,c)
    a,b = F(3,5),F(4,5)
    frames = [target,(ZAX,XAX,YAX),UNIT,(XAX,(0,b,-a),(0,a,b))]
    d = [disc(M,target).extract() for M in pair]
    assert d==[z*(p*(1-p))**2 for z in signs(t,H,x,k)[1]]
    for z,frame in enumerate(frames):
        record(name,z,matches(pair,frame),*d)
    ok = not delta or all(disc(M,target).extract()>0 for M in build(F(0)))
    note(name,p,H=H,X=x,K=k,steps=i,doublings=j,test=ok)


def perpendicular(name,p):
    Number.roots = {1:F(-1)}
    l,m = radical(1-p),radical(p)
    C,S = 1-2*p,2*l*m
    if C:
        scale = 4*(C-p**2/C)
        z = (scale+3*I*S)*radical(1/(scale**2+36*p*(1-p)))
        P = -C+I*S

        def pair(Z):
            return [matrix(P,P*h,1,2*m*P*Z,h*C*m*P*Z/p) for h in ks]
        ks = [s+I*radical_two for radical_two in [radical(2)] for s in (1,-1)]
        data = pair(z)
        frames = [UNIT]+[((-sign*m,l,0),ZAX,(l,sign*m,0)) for sign in (1,-1)]
        # sqrt(2) sqrt(p) sqrt(1-p) = basis bits 16,4,2.
        d = [disc(M,UNIT).extract(22) for M in data]
        assert d==[4*C,-4*C]
        rad = 2*p*(1-p)
        ok = any(v.data for f in frames for v in matches(pair(1),f))
    else:
        data = [matrix(F(1,2),s+2*I,F(1,2)+I,0,0) for s in (1,-1)]
        d = [disc(M,UNIT).extract() for M in data]
        assert d==[F(3,4),-F(13,4)]
        frames = [UNIT,(YAX,ZAX,XAX),(ZAX,XAX,YAX)]
        rad,ok = 1,True
    for i,frame in enumerate(frames):
        record(name,i,matches(data,frame),*d,rad)
    note(name,p,test=ok)


def projected(e,d):
    Number.roots = {1:F(-1)}
    if e:
        u = radical(1+e/2)
        w = radical(1+e)
        n = ((e-1+1/(1+e))*(1+e/2)+d*d)/(2*d)
        uno = u/(1+e/2)
        pair = [(u, n*uno+I, I), (u,(n-d)*uno+I*w/(1+e),I*w)]
    else:
        pair = [(1+I,sgn*d/2+2*I,I) for sgn in (1,-1)]
    a,b = pair

    def realdot(x,y):
        z = x*y.conj()
        return (z+z.conj())/2
    expected = ((0,d,0),(d,e,0),(0,0,-e))
    for i,j in product(range(3),repeat=2):
        assert (realdot(a[i],a[j])-realdot(b[i],b[j])).extract()==expected[i][j]
    return [disc(matrix(p,I*g,r,0,0),UNIT).extract() for r,p,g in pair]


def coplanar(name,a,b):
    A = (1,1/a,-1)
    b1 = ((1+b*b)-2*a*b)/2
    B = (b1,-a,1-b1)
    S = [[x*z+y*w for z,w in zip(B,A)] for x,y in zip(A,B)]
    r = S[2][2]
    u,v = S[0][2],S[1][2]
    T = [[-2*(r+u),-2*v],[-2*v,-2*(r-u)]]
    assert S[0][0]+S[1][1]==r and r*r<u*u+v*v
    assert A[0]*B[2]!=B[0]*A[2]
    e = 2*(1-4*B[2])
    assert T[1][1]==-e
    d = F(-1 if e<0 else 1)
    # c=-(D+R)/2 and p=(-D+3R)/2.
    c = (F(-1,2),0,F(-1,2))
    p = (F(-1,2),0,F(3,2))
    assert dot(c,A)==0 and dot(p,A)*dot(c,B)==1 and 2*dot(p,A)*dot(p,B)==e
    gaps = projected(abs(e),d)
    ok = False
    for idx,(x,y) in enumerate(((1,0),(a,1),(b,1))):
        Number.roots = {1:F(-1)}
        inv = radical(F(1)/(x*x+y*y))
        V = ((-y*inv,x*inv,0),ZAX,(x*inv,y*inv,0))
        rows = []
        for i in range(5):
            s,t,z,h,k = [int(j==i) for j in range(5)]
            vals = amplitudes(matrix(s,t,z,I*h,I*k),V)
            assert not any(mask&1 for val in vals for mask in val.data)
            rows.append(vals)
        diff = []
        for scale,row in zip((6,1,1,1,1),zip(*rows)):
            first = 2*dot(A,row[:3])*dot(B,row[:3])
            other = dot(row[3:],[dot(col,row[3:]) for col in T])
            ok |= bool(first.data)
            diff.append(scale*(first+other))
        record(name,idx,diff,*gaps)
    note(name,a,b,e=e,test=ok)


def save(name,rows):
    with open(name+".csv","w",newline="") as f:
        w = csv.DictWriter(f,rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__=="__main__":
    for j,p in enumerate("1/100 1/8 1/4 1/3 49/100 1/2 51/100 3/4 99/100".split()):
        tilt("tilt"+str(j),F(p))
    for j,p in enumerate("1/100 1/5 1/3 49/100 1/2".split()):
        perpendicular("perp"+str(j),F(p))
    cot = list(map(F,"-2 -1 -1/4 0 1/4 1 2".split()))
    for j,(a,b) in enumerate(product(cot,repeat=2)):
        if a and a!=b:
            coplanar("plane"+str(j),a,b)
    assert {int(F(row["e"])>0)-int(F(row["e"])<0) for row in TESTS
            if row["e"]!=""}=={-1,0,1}
    save("sectors",CASES)
    save("controls",TESTS)
