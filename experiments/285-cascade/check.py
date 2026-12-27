"""285. Check with polynomial arithmetic on 24th roots, sphere quadrature
and polarization projectors. The field tests below use no floating point."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


class Ring:
    # Coefficients in powers of t=exp(i pi/12), t^8=t^4-1.
    def __init__(self,v):
        w = list(v)
        while len(w)>8:
            tail = w.pop()
            w[-4] += tail
            w[-8] -= tail
        self.v = tuple(w+[0]*(8-len(w)))

    def __add__(self,w):
        return Ring([a+b for a,b in zip(self.v,lift(w).v)])

    __radd__ = __add__

    def __neg__(self):
        return Ring([-v for v in self.v])

    def __sub__(self,w):
        return self+(-w)

    def __rsub__(self,w):
        return -self+w

    def __mul__(self,w):
        if not isinstance(w,Ring):
            return Ring([a*w for a in self.v])
        out = [0]*15
        for j,a in enumerate(self.v):
            if a:
                for k,b in enumerate(w.v):
                    if b:
                        out[j+k] += a*b
        return Ring(out)

    __rmul__ = __mul__

    def __truediv__(self,w):
        return self*Q(1,w)

    def __eq__(self,w):
        return self.v==lift(w).v

    def conj(self):
        return sum((a*ROOT[-j] for j,a in enumerate(self.v) if a),lift(0))


def lift(x):
    return x if isinstance(x,Ring) else Ring([x])


ROOT = [Ring([0]*j+[1]) for j in range(24)]
i = ROOT[6]
s2,s3 = ROOT[3]+ROOT[-3],ROOT[2]+ROOT[-2]
assert i*i==-1 and s2*s2==2 and s3*s3==3


def parts(x,d):
    v = lift(x).v
    a,b = v[0],v[1] if d==2 else -v[6]
    assert x==a+b*(s2 if d==2 else s3)
    return Q(a),Q(b)


def sign(x,d):
    a,b = parts(x,d)
    r,t = a.numerator*b.denominator,b.numerator*a.denominator
    if not t:
        return (r>0)-(r<0)
    return 1 if (r>isqrt(d*t*t) if t<0 else r>=-isqrt(d*t*t)) else -1


def adj(x):
    return lift(x).conj()


def sq(x):
    return adj(x)*x


def real(x):
    return (x+adj(x))/2


def det(x,y):
    return (adj(x)*y-x*adj(y))*(-i)/2


def dot(a,b):
    return sum((x*y for x,y in zip(a,b,strict=True)),lift(0))


def star(v):
    return [adj(x) for x in v]


def apply(M,v):
    return [dot(row,v) for row in M]


def transpose(A):
    return list(zip(*A,strict=True))


def block(A,cols):
    return [[dot(c,apply(A,d)) for d in cols] for c in cols]


def trace(M):
    return sum(sq(x) for row in M for x in row)


def project(v):
    size = dot(v,star(v)).v[0]
    assert dot(v,star(v))==size and size>0
    return [[lift(a)*adj(b)/size for b in v] for a in v]


def table(M,P,Q):
    # Each power is <M|P tensor Q|M>. Use normalized projectors
    # rather than normalizing the input vectors by square roots.
    def vector(P):
        return [project(v) for v in P]
    results = []
    for U,V in product(vector(P),vector(Q)):
        left = transpose([apply(U,col) for col in transpose(M)])
        transformed = [apply(V,row) for row in left]
        results.append(sum(dot(star(row),t) for row,t in zip(M,transformed)))
    assert sum(results)==trace(M)
    return results


B0 = [(1,0),(0,1)]
B1 = [(1,1),(1,-1)]
POL = [(1,i),(1,-i)]


def readings(M):
    x,y,z,t = table(M,B0,POL)
    p,q,r,s = table(M,B1,POL)
    constant = (x+z-y-t)/2
    assert p+r-q-s==2*constant
    # A circular analyzer on arm two only sees its selected path
    # in that basis. Also compute the dephased swapped reading.
    reverse = []
    for basis in (B0,B1):
        for arm in POL:
            columns = [dot(star(arm),v) for v in POL]
            assert sorted(int(sq(x).v[0]) for x in columns)==[0,4]
            for v in basis:
                # XY vectors have squared length 1, diagonals 2.
                # In both cases each circular path has probability 1/2.
                size = sum(t*t for t in v)
                assert all(sq(dot(star(v),e))==size for e in POL)
                value = sum(sq(dot(star(arm),apply(M,star(e)))) for e in POL)/8
                reverse.append(value)
                kept = sum(sq(dot(star(v),apply(M,star(h)))*c) for h,c in zip(POL,columns))/(8*size)
                assert kept==sq(dot(star(v),apply(M,star(arm))))/(2*size)
    return (constant,x-y-constant,p-q-constant),reverse


def gram(M):
    a,b,c,d = table(M,B0,B0)
    l,m,n,p = table(M,B0,B1)
    e,f,g,h = table(M,B1,B1)
    assert b==c and f==g
    pairs = [[a,(l-m)/2,(a+d)/2-2*f],[(l-m)/2,b,(n-p)/2],
             [(a+d)/2-2*f,(n-p)/2,d]]
    return block(pairs,[(Q(1,2),0,Q(1,2)),(Q(1,2),0,Q(-1,2)),(0,1,0)])


def equal(M):
    # In five angular harmonics, evaluation at fifth roots is
    # injective because 0,1,-1,2,-2 are distinct modulo five.
    assert sorted(k%5 for k in [0,1,-1,2,-2])==list(range(5))
    # Use five other rational directions to extract the coefficients
    # of that same trigonometric polynomial by direct interpolation.
    points = B0+B1+[(2,1)]
    data = [sq(dot(v,apply(M,v)))/sum(t*t for t in v)**2 for v in points]
    x,y,z,w,r = data
    u,b,v,c = (x+y)/2,(x-y)/4,(z+w)/2,(z-w)/4
    aa = u+v-trace(M)/2
    bb,cc = u-aa,v-aa
    bc = (25*(r-aa)-9*bb-16*cc-30*b-40*c)/24
    return [[aa,b,c],[b,bb,bc],[c,bc,cc]],data


def ellipse(M,d):
    a,b,c = (M[0][0]+M[1][1])/2,(M[0][0]-M[1][1])/2,M[0][1]
    independent = gram(M)
    from_samples,points = equal(M)
    expected = [[real(adj(x)*y) for x in (a,b,c)] for y in (a,b,c)]
    assert independent==from_samples==expected
    p,q,r = det(b,c),det(a,c),-det(a,b)
    current,rev = readings(M)
    assert current==(2*p,2*q,2*r)
    score = p*p-q*q-r*r
    aa,bb,cc = (independent[j][j] for j in range(3))
    h,v,w = independent[0][1],independent[0][2],independent[1][2]
    assert score==bb*cc-w*w-aa*(bb+cc)+h*h+v*v
    if p!=0 and score==0 or p==q==r==0 and sign(aa-bb-cc,d)<=0:
        winding = None
    else:
        winding = 2*sign(p,d) if sign(score,d)>0 else 0
    return winding,current,points,rev


def directions():
    axes = [tuple(int(h==j) for h in range(3)) for j in range(3)]
    return [(Q(1,15),tuple(lift(v*x) for x in e)) for e in axes for v in (1,-1)]+[
        (Q(3,40),tuple(s3*x/3 for x in e)) for e in product((1,-1),repeat=3)]


def sphere():
    nodes = directions()
    assert sum(w for w,x in nodes)==1
    for j,k in product(range(3),repeat=2):
        assert sum(w*x[j]*x[k] for w,x in nodes)==Q(j==k,3)
        for r,s in product(range(3),repeat=2):
            assert sum(w*x[j]*x[k]*x[r]*x[s] for w,x in nodes)==Q(
                (j==k and r==s)+(j==r and k==s)+(j==s and k==r),15)
    for _,x in nodes:
        assert dot(x,x)==1 and dot(x,x)!=0
    projectors = [(w,project(x)) for w,x in nodes]
    for j,k in product(range(3),repeat=2):
        assert sum(w*(int(j==k)-P[j][k]) for w,P in projectors)==Q(2*int(j==k),3)


def tensor(A,L):
    assert trace(A)==L and sum(A[k][k] for k in range(3))==0
    # Numerically exact 14-node integration of both dipole matrix
    # elements without state scaling, in a complex p basis.
    nodes = directions()
    assert sum(w*sq(dot(x,apply(A,x))) for w,x in nodes)==Q(2*L,15)
    paths = []
    for h in ((s2/2,i*s2/2,0),(s2/2,-i*s2/2,0),(0,0,1)):
        u,v = [],[]
        for k in range(3):
            u.append(sum(w*x[k]*dot(star(h),x)*dot(x,apply(A,x)) for w,x in nodes)*15/2)
            v.append(sum(w*x[k]*dot(h,x) for w,x in nodes)*3)
        paths.append((u,v))
    for j,k in product(range(3),repeat=2):
        assert sum(u[j]*v[k] for u,v in paths)==A[j][k]
    return ([[dot(r,star(s)) for r in A] for s in A],
            [[[x*adj(y) for x in u] for y in u] for u,_ in paths])


def read(file,header):
    with (Path(__file__).resolve().parent/file).open(newline="") as source:
        rows = csv.reader(source)
        assert next(rows)==header.split()
        return list(rows)


def run(details):
    rows = read("states.csv","state d L T A B C W passed")
    results = {name:rest for name,*rest in rows}
    tests = read("controls.csv","test value passed")
    records = {name:(v,int(pass_)) for name,v,pass_ in tests}
    assert len(rows)==len(results) and len(records)==len(tests)
    errors = []
    def control(key,value,ok=True):
        assert records.pop(key)==(str(value),int(ok)),key
        if not ok:
            errors.append(key)

    def case(name,d,L,H,target):
        H = [list(map(lift,r)) for r in H]
        w,coefficients,points,other = ellipse(H,d)
        cols = [" ".join(map(str,parts(x,d))) for x in (trace(H),*coefficients)]
        expected = [str(d),str(L),*cols,str(w),str(int(w==target))]
        assert results.pop(name)==expected,(name,expected)
        assert sign(trace(H),d)>0
        if w!=target:
            errors.append(name)
        if details:
            print("285",name,"turns",w)
        return coefficients,points,other

    sphere()
    control("moments",1)
    control("longitudinal_rejected",1)
    control("five",1)
    for name,t,sign0,target in [("cyclic",0,1,-2),("rotated",Q(1,2),1,0),("reverse",0,-1,2)]:
        # tan(alpha/2) = 1/2 for the rotated wave.
        c = Q(1-t*t,1+t*t)
        s = Q(2*t,1+t*t)
        tensor0 = [[1,0,0],[0,ROOT[8*sign0],0],[0,0,ROOT[-8*sign0]]]
        A = block(tensor0,[(c,-s,0),(s,c,0),(0,0,1)])
        rho,_ = tensor(A,3)
        assert rho==[[1,0,0],[0,1,0],[0,0,1]]
        H = block(A,[(s2/2,-s2/2,0),(s2*s3/6,s2*s3/6,-s2*s3/3)])
        case(name,3,3,H,target)
    control("isotropic",3)

    for direction in (-1,1):
        reference = None
        for sig in (-1,1):
            q = sig*s2
            name = ("plus" if sig>0 else "minus")+("_conj" if direction<0 else "")
            j = i*direction
            A = [[1,j,q/2],[j,-1,-j*q/2],[q/2,-j*q/2,0]]
            marginals = tensor(A,6)
            if reference is None:
                reference = marginals
            assert reference==marginals
            J = block(A,[(s2/2,0,s2/2),(0,1,0)])
            (a,b,c),_,_ = case(name,2,6,J,2*direction if sig>0 else 0)
            # Conditional partner reading given e_z and (e_x+e_z)/sqrt(2).
            U = [[A[h][k] for k in range(3)] for h in (0,1)]
            outcomes = [dot(r,star(r))-sq(r[0]+r[2])/2 for r in U]
            assert sum(outcomes)==Q(7,2)
            p = outcomes[0]*2/7
            assert 14*p==7-2*q
            control("partner_"+name," ".join(map(str,parts(p,2))))
            assert c==0
            margin = (a*sign(a,2)-b*sign(b,2))*sig
            for level in (7,9):
                enough = sign(margin*2**level-48*(1+s2),2)>0
                control("cone_"+name+"_"+str(2**level),int(enough),enough==(level==9))
    control("dephased_pairs",2)

    def pair(name,triples,targets,tests):
        Ms = [[[lift(a),lift(b)],[lift(b),lift(c)]] for a,b,c in triples]
        norms = [trace(M)+sq(M[0][0]+M[1][1]) for M in Ms]
        L = max(Q(x.v[0]) for x in norms)
        for x in norms:
            assert x==x.v[0] and sign((L-x)/2,2)>=0
        for u,v in tests:
            assert table(Ms[0],u,v)==table(Ms[1],u,v)
            assert trace(Ms[0])==trace(Ms[1])
        if tests:
            control("settings_"+name,len(tests))
        return [case(name+suffix,2,L,M,t) for suffix,M,t in zip(("_a","_b"),Ms,targets)]

    def pol(r):
        return [(1,r*i),(r*i,1)]

    for index,f in enumerate([Q(1,8),Q(1,2),Q(7,8),Q(99,100)]):
        c = 1+f*f
        r = ((1+f)/2)**2
        triples = [((1-t*f*f)/c,i*f*(1+t)/c,(t-f*f)/c) for t in (-r,r)]
        pair("elliptic"+str(index),triples,[2,0],[(pol(f),pol(y)) for y in (0,Q(1,2),1)])
    pair("linear",[(i,1,s*i) for s in (1,-1)],[0,-2],
         [(B0,[(x,y),(-y,x)]) for x,y in [(1,0),(3,4),(0,1)]])
    pair("mixed",[(2+i,1,s*2-i) for s in (1,-1)],[0,-2],[(B0,POL)])
    first,last = pair("circular",[(a+3,i,a-3) for a in (2,2*i)],[2,0],[(POL,POL)])
    assert first[2]==last[2]
    control("swapped",1)
    first,last = pair("parallel",[(1,0,1),(1,i,-1)],[0,2],[])
    assert first[1]==last[1]==[1]*5 and first[0]==(0,0,0)
    assert trace([[1,0],[0,1]])==2 and trace([[1,i],[i,-1]])==4
    control("equal_absolute",1)
    assert ellipse([[lift(2),lift(0)],[lift(0),lift(0)]],2)[0] is None
    control("nodal",1)
    assert not records and not results
    print("285 verified",len(rows),"states and",len(tests),"controls, misses",errors)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    run(parser.parse_args().details)
