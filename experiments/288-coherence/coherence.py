"""288. Conditional planes, visible relative phases and path projections."""
import csv
from fractions import Fraction as F
from itertools import combinations, product


# Arithmetic as in 285, restricted to d=2. Division also accepts
# real quadratic denominators for the conditional probabilities.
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
        if isinstance(q,Z):
            a,b = q.real()
            return (self*Z(a,-b))/(a*a-2*b*b)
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



DIMS = range(3)
H = ((R/2,I*R/2,0),(R/2,-I*R/2,0),(0,0,1))
X = (R/2,0,R/2)
Y = (0,1,0)
N = (-R/2,0,R/2)
CART = [(1,0,0),(0,1,0),(0,0,1)]
EDGES = [(0,1),(0,2),(1,2)]
EPS = [Z(),Z(F(1,2**20)),Z(F(1,2**80)),Z(F(1,4)),R-1,
       Z(F(1,2)),Z(1-F(1,2**20)),ONE]


def norm2(M):
    return sum(length(row) for row in M)


def symmetric(a,b,c,h,f,g):
    return ((a,h,f),(h,b,g),(f,g,c))


def qwave(q,orientation=1):
    u = I*orientation
    return symmetric(1,-1,0,u,q/2,-u*q/2)


def qmix(e):
    return channel(e,e,e)


def channel(u,v,w):
    return ((ONE,z(u),z(v)),(z(u).bar(),ONE,z(w)),(z(v).bar(),z(w).bar(),ONE))


def fac(k):
    return [ONE,R*(1+I)/2,I,R*(I-1)/2,-ONE,-R*(1+I)/2,-I,R*(1-I)/2][k%8]


def delay(*angles):
    def harmonic(order):
        return sum(fac(k*order) for k in angles)/len(angles)
    a,b = harmonic(1),harmonic(2)
    return channel(b,a,a.bar())


def paths(A):
    # Three unnormalized path tensors in laboratory coordinates.
    return [[r*t for r in matvec(A,bar(h)) for t in h] for h in H]


def combined(E,C):
    return sum(C[j][k]*E[j]*E[k].bar() for j,k in product(DIMS,repeat=2))


def density(A,C):
    columns,L = paths(A),norm2(A)
    W = list(zip(*columns))
    return [[sum(C[j][k]*a[j]*b[k].bar() for j,k in product(DIMS,repeat=2))/L
             for b in W] for a in W]


def probe(A,C,U,V):
    # Read each intermediate contribution before taking its weighted square.
    channel_values = [pair(A,bar(U),bar(h))*dot(bar(V),h) for h in H]
    val = combined(channel_values,C)/(length(U)*length(V))
    assert val.sign()>=0
    return val


def diagonal(A):
    return sum(A[j][j] for j in range(len(A)))


def linear(a,b,t):
    return [x+t*y for x,y in zip(a,b)]


def projected(data):
    # Resolve |x|²,|y|²,|x+y|²/2,|x+iy|²/2 into x conj(y).
    # For conjugated analyzer x-i y the fourth score uses -Im(x conj y).
    x,y,p,q = data
    v = (x+y)/2
    h = p-v+I*(v-q)
    return x,h,p-v-I*(v-q),y


def settings(plane):
    a,b = (CART[j] for j in plane)
    return (a,b,linear(a,b,1),linear(a,b,I),linear(a,b,-1),linear(a,b,-I))


def scan(A,C):
    # Reconstruct each normalized plane block by two successive
    # polarization identities. All readings have a common total.
    target = density(A,C)
    assert diagonal(target)==1
    blocks = []
    dark = 0
    for p,q in product(EDGES,repeat=2):
        Xs,Ys = settings(p),settings(q)
        for plane,basis in ((p,Xs),(q,Ys)):
            assert all(v[3-sum(plane)]==0 for v in basis)
        M = [[probe(A,C,x,y)/norm2(A) for y in Ys] for x in Xs]
        total = sum(M[i][j] for i,j in product(range(2),repeat=2))
        bases = ((0,1),(2,4),(3,5))
        for i,j in product(bases,repeat=2):
            assert sum(M[a][b] for a,b in product(i,j))==total
        idx = [3*i+j for i,j in product(p,q)]
        if total==0:
            dark += 1
            assert all(target[i][j]==0 for i,j in product(idx,repeat=2))
            continue
        rows = [projected([v/total for v in row[:4]]) for row in M[:4]]
        coeff = [projected(row) for row in zip(*rows)]
        block = [[coeff[2*(i%2)+j%2][2*(i//2)+j//2] for j in range(4)] for i in range(4)]
        assert diagonal(block)==1
        assert all(block[i][j]*total==target[r][s] for i,r in enumerate(idx) for j,s in enumerate(idx))
        blocks.append((idx,block))

    pivot = next(j for indices,block in blocks for i,j in enumerate(indices) if block[i][i]!=0)
    ratios = {}
    for indices,block in blocks:
        if pivot in indices:
            i = indices.index(pivot)
            for a,j in enumerate(indices):
                r = block[a][a]/block[i][i]
                assert ratios.setdefault(j,r)==r
    assert len(ratios)==9
    scale = sum(ratios.values())
    seen = {}
    for indices,block in blocks:
        total = sum(ratios[i] for i in indices)/scale
        for a,i in enumerate(indices):
            for b,j in enumerate(indices):
                val = total*block[a][b]
                assert seen.setdefault((i,j),val)==val
    assert all(seen.get((i,j),0)==target[i][j] for i,j in product(range(9),repeat=2))
    return dark


def patterns():
    for mask in range(8):
        C = channel(*(F((mask>>i)&1,4) for i in DIMS))
        assert determinant(C).sign()>0
        yield mask,C


def determinant(M):
    return sum(M[0][j]*(M[1][(j+1)%3]*M[2][(j+2)%3]-M[2][(j+1)%3]*M[1][(j+2)%3])
               for j in DIMS)


def connected(rows,mask,active):
    edges = {(j,k) for bit,(j,k) in enumerate(EDGES)
             if rows[j][k] or mask>>bit&1}
    if rows[2][2]:
        edges.add((0,2))
    nodes = set(active)
    component = {active[0]}
    for _ in range(2):
        component |= {b for a in component for b in nodes if tuple(sorted((a,b))) in edges}
    return component==nodes


def graph_cases():
    totals = {}
    for mask,C in patterns():
        ambiguous = False
        # 3 encodes i. The only scalar operations are equality,
        # negation, and doubling for the trace condition.
        for a,b,c,d,h in product((0,1,-1,3,-3),repeat=5):
            if not any((a,b,c,d,h)):
                continue
            M = symmetric(a,b,-2*h,h,c,d)
            support = [j for j in DIMS if any(M[j])]
            bits = sum(1<<j for j in support)
            ok = connected(M,mask,support)
            if 2 in support:
                # One adjacent factor calibrates alpha. If the
                # trace joins the columns the same conclusion holds.
                assert c or d or (h and M[2][2])
            if not ok:
                ambiguous = True
                assert not mask&1 and not M[2][2]
                if mask==6:
                    assert bits==3 and not any((c,d,h))
            row = totals.setdefault((mask,bits),[0,0,0])
            row[0] += 1
            row[1] += int(not ok)
            row[2] += int(not ok and bits==3)
        assert ambiguous==(mask%2==0)
    return [(i,j,*v) for (i,j),v in sorted(totals.items())]


def winding(A,x,y):
    # On r=x+t y the trace is a quadratic. Count crossings of the
    # negative real axis after rotating its leading coefficient.
    p,q,r = pair(A,x,x),2*pair(A,x,y),pair(A,y,y)
    if r==0:
        return None
    u,v = p*r.bar(),q*r.bar()
    b,c,w = u.im(),v.im(),norm(r)
    if c==0:
        return None if b==0 and (v*v-4*w*u).sign()>=0 else 0
    s = (u*c*c-v*b*c+w*b*b).sign()
    return None if not s else -2*c.sign()*int(s<0)


def slopes(k):
    x,y = (1,0,k),Y
    for orientation in (1,-1):
        a,b = [qwave(t*R/k,orientation) for t in (1,-1)]
        assert (winding(a,x,y),winding(b,x,y))==(2*orientation,0)
        for mask,C in patterns():
            hidden = {1:[0,4],-1:[0,2]}[orientation]
            assert (density(a,C)==density(b,C))==(mask in hidden)
        for t in (0,1):
            assert density(a,delay(t,t+4))==density(b,delay(t+2,t+6))
    for i in range(4):
        for a,b in ((2,1),(1,2),(1,1)):
            w = b*fac(2*i)
            D = symmetric(a+w,-a-w,0,I*(a-w),0,0)
            assert winding(D,x,y)==(2*(a-b) if a!=b else None)
            assert winding(D,Y,CART[2]) is None


def counts(A,e):
    C = qmix(e)
    axes = [X,Y,linear(X,Y,1),linear(X,Y,-1)]
    labels = [linear(X,Y,t) for t in (I,-I)]
    table = [[probe(A,C,x,y) for y in labels] for x in axes]
    assert table[2]==table[3]==[(a+b)/2 for a,b in zip(*table[:2])]
    return tuple(v for row in table for v in row)


def model(x,y,t,K):
    # Transform from target frame to laboratory.
    frame = list(zip(X,Y,N))
    M = symmetric(x,y,-x-y,I*t,K*x,I*K*t)
    return [[pair(M,r,s) for s in frame] for r in frame]


def conditional(e):
    K = (1+e)/(1-e)
    a,b = model(ONE,ONE,ONE,K),model(-ONE,ONE,ONE,K)
    assert winding(a,X,Y)==0 and winding(b,X,Y)==-2
    assert norm2(a)!=norm2(b)
    raw = counts(a,e)
    assert counts(b,e)==raw and sum(raw).sign()>0
    assert raw[0]==raw[1] and raw[2]==raw[3]


def calibrated():
    # Quadratic interpolation in x,z at fixed y/x. The xz
    # coefficients cancel so only their rational squares are needed.
    u = F(209,91)
    values = []
    for t in (1,-1):
        def readings(x,z):
            H = model(x,t*F(26,7)*x,z,3)
            return counts(H,Z(F(1,2)))+(norm2(H),)
        a,b,c = readings(1,0),readings(0,1),readings(1,1)
        assert all(x+y==z for x,y,z in zip(a,b,c))
        p = (u if t==1 else u-1)*F(7,26)
        q = 1 if t==1 else 2
        values.append(tuple(p*x+q*y for x,y in zip(a,b)))
        # Positive rescaling on each signed component preserves W:
        # x and y retain sign, z remains positive.
        assert p>0 and q>0
        assert winding(model(t,1,1,3),X,Y)==(0 if t==1 else -2)
    assert values[0]==values[1]
    return values[0][-1].rational()


def visibility(e):
    mix = qmix(e)
    a,b = qwave(R),qwave(-R)
    left,right = density(a,mix),density(b,mix)
    gap = sum(norm(x-y) for l,r in zip(left,right) for x,y in zip(l,r))
    assert gap==16*e*e/9
    assert (gap==0)==(e==0)
    scores = []
    fractions = []
    for sign,A in ((1,a),(-1,b)):
        raw = counts(A,e)
        dx,dy = raw[0]-raw[1],raw[2]-raw[3]
        assert dx==e*sign/2+(1-e)*R/4
        assert dy==e*(R-sign)+(1-e)*R
        assert dy.sign()==1
        scores.append(dx.sign())
        bands = [sum(probe(A,mix,x,y) for y in (N,Y)) for x in CART[:2]]
        assert sum(bands)==F(7,2)
        value = bands[0]*2/7
        assert value==ONE/2-e*R*sign/7
        fractions.append(value)
    assert scores==[1,(R-1-e).sign()]
    assert (fractions[0]==fractions[1])==(e==0)
    return scores[1]


def main():
    controls = []
    def note(key,value,ok=True):
        controls.append((key,value,int(ok)))
    cases = graph_cases()
    assert sum(r[2] for r in cases)==8*3124
    note("supports",sum(r[2] for r in cases))
    assert determinant(channel(0,1,1)).sign()<0
    note("negative_det",1)
    assert delay(1,-1)==channel(0,R/2,R/2)
    assert delay(0,4)==channel(1,0,0) and delay(2,6)==channel(-1,0,0)
    # Integrals on [0,j pi/4] multiplied by pi.
    def integral(j,h):
        return (fac(j*h)-1)*(-4*I)/(j*h)
    assert integral(4,1)==2*I and integral(4,2)==0 and integral(2,2)==2*I
    note("precession",1)

    P = [symmetric(1,-1,0,I,0,0),symmetric(1,-1,0,-I,0,0),
         qwave(R),qwave(-R),symmetric(1,-1,0,0,0,0),symmetric(1,1,-2,0,0,0)]
    dark = 0
    for j,A in enumerate(P):
        for i,C in enumerate((qmix(0),qmix(F(1,4)),qmix(1),delay(1,-1))):
            zero = scan(A,C)
            dark += zero
            note(f"dark_{j}_{i}",zero)
        print("288 tomography",j,flush=True)
    note("some_dark",dark,dark>0)
    for j,k in enumerate((1,F(1,8),8,-1)):
        slopes(k)
        note(f"slope_{j}",1)

    for j,e in enumerate(EPS):
        note(f"margin_{j}",visibility(e))
        if e!=1:
            conditional(e)
            note(f"conditional_{j}",1)
    note("calibrated_L",calibrated())

    for A,w in ((P[0],2),(P[5],0)):
        assert winding(A,*CART[:2])==w
        for U in (CART[0],CART[1],(1,1,0)):
            for V in H[:2]:
                assert probe(A,qmix(0),U,V)==probe(A,qmix(1),U,V)
    J = symmetric(-2,1,1,0,0,0)
    assert winding(J,Y,CART[2])==0
    assert pair(J,H[2],H[2])==-2*pair(J,H[1],H[0])!=0
    note("endpoints",1)

    for name,header,data in (
        ("cases","mask support inputs ambiguous diagonal",cases),
        ("controls","test value passed",controls)):
        with open(name+".csv","w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
    print("288",len(cases),"rows",len(controls),"controls, misses",
          [test for test,_,ok in controls if not ok])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
