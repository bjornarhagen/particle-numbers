"""288. Audit via rotations, local projectors and exact column sign changes."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


class Ring:
    # As in 285. Coefficients in powers of t=exp(i pi/12), t^8=t^4-1.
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


def read(file,header):
    with (Path(__file__).resolve().parent/file).open(newline="") as source:
        rows = csv.reader(source)
        assert next(rows)==header.split()
        return list(rows)



LAB = [(1,0,0),(0,1,0),(0,0,1)]
X,Y,N = (s2/2,0,s2/2),LAB[1],(-s2/2,0,s2/2)
LIN = ((1,0),(0,1),(s2/2,s2/2),(s2/2,-s2/2))
CIRC = ((s2/2,i*s2/2),(s2/2,-i*s2/2))
ANALYZERS = LIN+CIRC
ANGLES = [lift(0),lift(Q(1,2**20)),lift(Q(1,2**80)),lift(Q(1,4)),s2-1,
          lift(Q(1,2)),lift(1-Q(1,2**20)),lift(1)]


def cartesian(A):
    return [list(map(lift,row)) for row in A]


def q_tensor(q,phase=i):
    return cartesian([[1,phase,q/2],[phase,-1,-q*phase/2],[q/2,-q*phase/2,0]])


def mixture(e):
    return [(e,lift(1))]+[((1-e)/4,v) for v in [1,i,-1,-i]]


def emissions(A,law):
    outputs = []
    for p,z in law:
        if p==0:
            continue
        c = real(z)
        s = (z-adj(z))*(-i)/2
        assert c*c+s*s==1
        M = [apply([(c,s,0),(-s,c,0),(0,0,1)],row) for row in A]
        assert trace(A)==trace(M)
        outputs.append((p,M))
    return outputs


def state(outputs):
    flattened = [(p,sum(M,[])) for p,M in outputs]
    return [[sum(p*row[j]*adj(row[k]) for p,row in flattened)
             for k in range(9)] for j in range(9)]


def probabilities(outputs,u,v):
    return sum(p*sq(dot(star(u),apply(M,star(v)))) for p,M in outputs)


def cross(actions):
    return [x*y for x in actions[0] for y in actions[1]]


def restrict(mat,indices):
    return [[mat[r][s] for s in indices] for r in indices]


def inversion(A,law):
    outputs = emissions(A,law)
    density = state(outputs)
    # For the six cardinal projectors P, sum P Tr(P M) = M+I Tr M.
    # Hence the dual matrices are P-I/3. Tensor products undo both arms.
    dual = []
    for u in ANALYZERS:
        P = project(u)
        dual.append([[P[j][k]-Q(int(j==k),3) for k in range(2)] for j in range(2)])
    duals = [[[dual[l][j//2][k//2]*dual[r][j%2][k%2] for k in range(4)]
              for j in range(4)] for l,r in product(range(6),repeat=2)]
    dark = 0
    normalized = []
    for a,b in product(range(3),repeat=2):
        indices = [3*x+y for x,y in product(range(3),repeat=2) if x!=a and y!=b]
        observed = []
        for u,v in product(ANALYZERS,repeat=2):
            # Insert a zero in the propagation direction on each arm.
            polar1 = list(u)
            polar2 = list(v)
            polar1.insert(a,0)
            polar2.insert(b,0)
            assert dot(LAB[a],polar1)==0 and dot(LAB[b],polar2)==0
            observed.append(probabilities(outputs,polar1,polar2))
        total = sum(observed)/9
        for j,k in product(range(3),repeat=2):
            assert sum(observed[12*j+2*k+offset] for offset in (0,1,6,7))==total
        block = [[sum(p*D[j][k] for p,D in zip(observed,duals))
                  for k in range(4)] for j in range(4)]
        assert block==restrict(density,indices)
        if total==0:
            assert all(t==0 for row in block for t in row)
            dark += 1
        else:
            assert total==total.v[0] and total.v[0]>0
            normalized.append((indices,[[x/total.v[0] for x in row] for row in block]))
    # Propagate scale across overlapping non-dark blocks by shared
    # diagonals. The common overall scale is fixed by the trace.
    values = {}
    while normalized:
        count = len(normalized)
        for idx,B in normalized.copy():
            linked = [j for j in range(4) if (idx[j],idx[j]) in values and B[j][j]!=0]
            if not linked and values:
                continue
            scale = lift(1)
            if values:
                j = linked[0]
                scale = values[idx[j],idx[j]]/B[j][j].v[0]
            for r,t in product(range(4),repeat=2):
                z = B[r][t]*scale
                assert values.setdefault((idx[r],idx[t]),z)==z
            normalized.remove((idx,B))
        assert len(normalized)<count
    factor = sum(values.get((j,j),lift(0)) for j in range(9))
    assert factor!=0
    assert all(values.get((j,k),lift(0))*trace(A)==factor*density[j][k]
               for j,k in product(range(9),repeat=2))
    return dark


def test_supports():
    counts = {}
    # Units 1,i are coded by integers 1,9. For column signs,
    # doubling, and equality the codes are injective and exact.
    for entries in product((0,-1,1,-9,9),repeat=5):
        a,b,c,d,h = entries
        if not any(entries):
            continue
        matrix = ((a,h,c),(h,b,d),(c,d,-2*h))
        used = [k for k in range(3) if any(matrix[k])]
        mask = sum(2**k for k in used)
        hidden = set()
        for s,t in product((-1,1),repeat=2):
            phases = [1,s,t]
            if len({phases[k] for k in used})==1:
                continue
            U = [[matrix[r][k]*phases[k] for k in range(3)] for r in range(3)]
            if transpose(U)!=list(map(tuple,U)) or U[2][2]+2*U[0][1]:
                continue
            hidden.add(sum(2**m for m,(r,k) in enumerate([(0,1),(0,2),(1,2)])
                           if k in used and r in used and phases[k]!=phases[r]))
        if 2 in used:
            # Symmetry or trace already joins at least two columns.
            assert len(hidden)<=1
            # At least one of the adjacent links has fixed phase.
            assert all(not (entry&2 and entry&4) for entry in hidden)
        for bits in range(8):
            lost = any(edges&bits==0 for edges in hidden)
            if lost:
                assert bits%2==0 and not h
                if bits==6:
                    assert mask==3
            k = counts.setdefault((bits,mask),[0,0,0])
            k[0] += 1
            k[1] += int(lost)
            k[2] += int(lost and not (mask&4))
    return [(bits,mask,*vals) for (bits,mask),vals in sorted(counts.items())]


def winding(A,x,y):
    a = dot(x,apply(A,x))
    b = dot(x,apply(A,y))
    c = dot(y,apply(A,y))
    u,v,w = (a+c)/2,(a-c)/2,b
    f,g,h = det(v,w),det(u,w),det(u,v)
    delta = sign(f*f-g*g-h*h,2)
    if delta==0 and (f!=0 or sign(sq(u)-sq(v)-sq(w),2)<=0):
        return None
    return 2*sign(f,2) if delta>0 else 0


def delay_tests(k):
    x,y = (1,0,k),LAB[1]
    columns = [(s2/2,i*s2/2,0),(s2/2,-i*s2/2,0),LAB[2]]
    for orient in (1,-1):
        pair = [q_tensor(sig*s2/k,orient*i) for sig in (1,-1)]
        left,right = pair
        assert winding(left,x,y)==2*orient and winding(right,x,y)==0
        U,V = [block(A,list(map(star,columns))) for A in pair]
        for bits in range(8):
            def blocks(B):
                return [a*adj(b) for j,r in enumerate(B) for h,s in enumerate(B)
                        if j==h or bits&(1<<(j+h-1)) for a in r for b in s]
            # j+h=1,2,3 for the three off-diagonal pairs.
            assert (blocks(U)==blocks(V))==(bits in (0,4 if orient==1 else 2))
        for shift in (0,3):
            laws = [[(Q(1,2),ROOT[(j+offset+shift)%24]) for j in (0,12)]
                    for offset in (0,6)]
            assert state(emissions(left,laws[0]))==state(emissions(right,laws[1]))
    for a,b in [(2,1),(1,2),(1,1)]:
        for phase in (1,-1,i,-i):
            B = cartesian([[2*a,0,0],[0,2*b*phase,0],[0,0,0]])
            A = block(B,transpose(columns))
            val = winding(A,x,y)
            assert val==({1:2,0:None,-1:-2}[a-b])
            assert winding(A,Y,LAB[2]) is None


def measure(out):
    return [probabilities(out,apply(transpose([X,Y]),u),apply(transpose([X,Y]),v))
            for u in LIN for v in CIRC]


def weak(e):
    outputs = [emissions(q_tensor(t*s2),mixture(e)) for t in (1,-1)]
    U,V = map(state,outputs)
    assert sum(sq(a-b) for r,s in zip(U,V) for a,b in zip(r,s))==64*e*e
    assert (U==V)==(e==0)
    outcomes = []
    for out,t in zip(outputs,(1,-1)):
        p = measure(out)
        differences = [x-y for x,y in zip(p[::2],p[1::2])]
        assert differences[0]==(1-e)*s2/4+t*e/2
        assert differences[1]==s2-t*e
        assert sum(differences[:2])==2*differences[2]==2*differences[3]
        num = sum(probabilities(out,LAB[0],u) for u in (N,Y))
        den = num+sum(probabilities(out,Y,u) for u in (N,Y))
        assert den==Q(7,2) and 4*num==7-2*t*s2*e
        outcomes.append((sign(differences[0],2),num))
    assert outcomes[0][0]==1
    assert (outcomes[0][1]==outcomes[1][1])==(e==0)
    return outcomes[1][0]


def tilted(x,y,z,e):
    K = (1+s2) if e==s2-1 else (1+e)/(1-e.v[0])
    assert K*(1-e)==1+e
    # Write the lab tensor as x XX + ... by outer products.
    terms = [(x,X,X),(y,Y,Y),(-x-y,N,N)]
    for t,U,V in ((i*z,X,Y),(K*x,X,N),(i*K*z,Y,N)):
        terms.extend(((t,U,V),(t,V,U)))
    A = [[sum(t*U[j]*V[h] for t,U,V in terms) for h in range(3)] for j in range(3)]
    return A,measure(emissions(A,mixture(e)))


def equal_pair(e):
    a,u = tilted(1,1,1,e)
    b,v = tilted(-1,1,1,e)
    assert winding(a,X,Y)==0 and winding(b,X,Y)==-2
    assert all(sign(x,2)>0 for x in u)
    assert u==v and trace(a)!=trace(b)


def calibrated():
    # The readings are quadratic in x,y,z. Recover all mixed
    # terms by polarization, evaluating directly on the six sums.
    e = lift(Q(1,2))
    def powers(x,y,z):
        A,p = tilted(x,y,z,e)
        return p+[trace(A)]
    ax,ay,az = powers(1,0,0),powers(0,1,0),powers(0,0,1)
    def sub(p,x,y):
        return [u-r-s for u,r,s in zip(p,x,y)]
    assert all(x==0 for x in sub(powers(1,0,1),ax,az))
    assert all(x==0 for x in sub(powers(0,1,1),ay,az))
    cross_term = sub(powers(1,1,0),ax,ay)
    recovered = []
    for sign0,n in ((1,209),(-1,118)):
        x2,y2,z2,xy = Q(n,338),Q(2*n,49),1 if sign0==1 else 2,Q(n*sign0,91)
        assert x2*y2==xy*xy and x2>0 and z2>0
        recovered.append([u*x2+v*y2+w*z2+c*xy for u,v,w,c in zip(ax,ay,az,cross_term)])
        assert (xy<0)==(sign0==-1)
    assert recovered[0]==recovered[1]
    return parts(recovered[0][-1],2)[0]


def run(details):
    rows = read("cases.csv","mask support inputs ambiguous diagonal")
    assert [tuple(map(int,row)) for row in rows]==test_supports()
    saved = read("controls.csv","test value passed")
    checks = {k:(v,int(ok)) for k,v,ok in saved}
    assert len(checks)==len(saved)
    def check(k,v,ok=True):
        assert checks.pop(k)==(str(v),int(ok)),k

    check("supports",8*(5**5-1))
    bad = [[1,0,1],[0,1,1],[1,1,1]]
    assert dot((1,1,-2),apply(bad,(1,1,-2)))==-2
    for mask in range(8):
        C = [[1 if j==k else Q(bool(mask&(1<<(j+k-1))),4)
              for k in range(3)] for j in range(3)]
        assert all(sum(row)<2 for row in C)
    check("negative_det",1)
    assert (ROOT[3]+ROOT[-3])/2==s2/2 and ROOT[6]+ROOT[18]==0
    assert (ROOT[0]+ROOT[12])==0 and ROOT[6]*ROOT[6]==-1
    def gate(q,h):
        return (1-ROOT[(q*h)%24])*i*12/(q*h)
    assert gate(12,1)==gate(6,2)==2*i and gate(12,2)==0
    check("precession",1)
    def diag(a,b,c):
        return cartesian([[a,0,0],[0,b,0],[0,0,c]])
    waves = [q_tensor(lift(0)),q_tensor(lift(0),-i),q_tensor(s2),q_tensor(-s2),
             diag(1,-1,0),diag(1,1,-2)]
    laws = [mixture(lift(t)) for t in (0,Q(1,4),1)]+[[(Q(1,2),ROOT[t]) for t in (3,-3)]]
    total = 0
    for j,A in enumerate(waves):
        for l,law in enumerate(laws):
            dark = inversion(A,law)
            total += dark
            check(f"dark_{j}_{l}",dark)
        if details:
            print("288 inverted wave",j,flush=True)
    assert total>0
    check("some_dark",total)
    for j,k in enumerate([1,Q(1,8),8,-1]):
        delay_tests(k)
        check(f"slope_{j}",1)

    for j,e in enumerate(ANGLES):
        status = weak(e)
        assert status==(1 if j<4 else 0 if j==4 else -1)
        check(f"margin_{j}",status)
        if e!=1:
            equal_pair(e)
            check(f"conditional_{j}",1)
    check("calibrated_L",calibrated())
    for A,n in ((waves[0],2),(waves[-1],0)):
        assert winding(A,*LAB[:2])==n
        for a,b in product(LIN,CIRC):
            p,q = (*a,0),(*b,0)
            assert probabilities(emissions(A,laws[0]),p,q)==probabilities(emissions(A,laws[2]),p,q)
    assert winding(diag(-2,1,1),Y,LAB[2])==0
    check("endpoints",1)
    assert not checks
    print("288 verified",len(rows),"cases and",len(saved),"controls")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    run(parser.parse_args().details)
