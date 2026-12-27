"""Study 255. Exact ranks of directional data and pairs of normalized-state rays."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd


E = ((1,0,0),(0,1,0),(0,0,1))
BASIS = (((1,0,0),(0,-1,0),(0,0,0)),
         ((0,1,0),(1,0,0),(0,0,0)),
         ((1,0,0),(0,1,0),(0,0,-2)),
         ((0,0,1),(0,0,0),(1,0,0)),
         ((0,0,0),(0,0,1),(0,1,0)))
POWER = list(combinations(range(5),2))
MONO = sorted({tuple(sorted(key)) for key in product(range(3),repeat=3)})
TARGET = [tuple(int(i==j) for i in range(10)) for j in (0,1,4)]


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def add(u,v,scale=1):
    return tuple(a+scale*b for a,b in zip(u,v))


def cross(u,v):
    a,b,c = u
    x,y,z = v
    return b*z-c*y,c*x-a*z,a*y-b*x


def cubic(a,b):
    k = [sum(cross(a[j],b[j])[i] for j in range(3)) for i in range(3)]
    terms = dict.fromkeys(MONO,0)
    for i,j,r in product(range(3),repeat=3):
        terms[tuple(sorted((i,j,r)))] += (j==r)*k[i]-cross(a[j],b[r])[i]
    lap = [0]*3
    for key,value in terms.items():
        for i in set(key):
            if key.count(i)>=2:
                lap[sum(key)-2*i] += key.count(i)*(key.count(i)-1)*value
    assert lap==[8*s for s in k]
    # For mu=8 k/15, Delta A=15 mu. Check both current coefficients.
    return tuple(terms.values()),tuple(k)


def reading(data,n,odd):
    weights = [n[i]*n[j]*n[r] for i,j,r in MONO]
    a = tuple(dot(t,weights) for t,k in data)
    if not odd:
        return [a]
    # mu=8k/15 and nu=(8/5)A+mu |n|². Clear common denominators.
    mu = tuple(dot(k,n) for t,k in data)
    nu = add(tuple(3*x for x in a),mu,dot(n,n))
    return [mu,nu]


def eliminate(rows):
    pivots = {}
    for row in rows:
        while any(row):
            i = next(j for j,x in enumerate(row) if x)
            if i not in pivots:
                pivots[i] = row
                break
            base = pivots[i]
            nxt = [base[i]*x-row[i]*y for x,y in zip(row,base)]
            k = gcd(*nxt) or 1
            row = [x//k for x in nxt]
    return pivots


def nullspace(rows):
    pivots = eliminate(rows)
    for i in range(10):
        if i in pivots:
            continue
        v = [F(int(i==k)) for k in range(10)]
        for j in sorted(pivots,reverse=True):
            v[j] = -dot(v,pivots[j])/pivots[j][j]
        yield tuple(v)


def unpack(v):
    a,b,c,d,e,f,g,i,j,t = v
    return (e,-b,a),(c,f,i),(d,g,j),t


def pack(h,m,n,t):
    return (h[2],-h[1],m[0],n[0],h[0],m[1],n[1],m[2],n[2],t)


def simple(h,m,n,t):
    return not dot(h,m) and not dot(h,n) and cross(m,n)==tuple(t*s for s in h)


def q(h):
    return h[2]**2-h[0]**2-h[1]**2


def split(v):
    h,m,n,t = unpack(v)
    for u in ((1,0,1),(-1,0,1),(0,1,1),(0,-1,1)):
        if h[2]*u[2]!=h[0]*u[0]+h[1]*u[1]:
            break
    speed = 1
    while True:
        x = add([r/2 for r in h],u,speed)
        y = add(x,h,-1)
        if q(x)*q(y)<0:
            break
        speed *= 2
    normal = cross(x,y)

    def lift(col):
        # x dot p=0 and y dot (p-col)=0.
        w = cross(normal,x)
        return tuple(r*dot(y,col)/dot(y,w) for r in w)

    p0,p1 = lift(m),lift(n)

    def scales(p,r):
        return (dot(x,cross(p,r))/dot(x,x),
                dot(y,cross(add(p,m,-1),add(r,n,-1)))/dot(y,y))

    def residual(p,r):
        a,b = scales(p,r)
        return a-b-t

    err = residual(p0,p1)
    if err:
        for axis in (0,1):
            w = [p0,p1]
            w[axis] = add(w[axis],normal)
            slope = residual(*w)-err
            if slope:
                w[axis] = add((p0,p1)[axis],normal,-err/slope)
                p0,p1 = w
                break
    assert not residual(p0,p1)
    a,b = scales(p0,p1)
    left = pack(x,p0,p1,a)
    right = add(left,v,-1)
    assert simple(*unpack(left)) and simple(*unpack(right))
    return left,right


def witness(label,rows):
    basis = list(nullspace(rows))
    for coeff in product((0,1,-1),repeat=len(basis)):
        v = tuple(dot(c,coeff) for c in zip(*basis))
        h,m,n,t = unpack(v)
        if not any(h) or not (simple(h,m,n,t) or dot(h,m) or dot(h,n)):
            continue
        x,y = split(v)
        assert all(dot(row,x)==dot(row,y) for row in rows)
        if q(unpack(x)[0])<0:
            x,y = y,x
        total = sum(map(abs,x))+sum(map(abs,y))
        scale = 1/(1+4*total)
        assert scale*total<F(1,2)
        return dict(design=label,found=1,rank=2 if simple(h,m,n,t) else 4,
                    turns=" ".join(map(str,x)),flat=" ".join(map(str,y)),scale=scale)
    return dict(design=label,found=0,rank="",turns="",flat="",scale="")


def controls(data):
    out = {}

    def check(key,hypothesis):
        assert hypothesis,key
        out[key] = 1

    check("isomorphism",len(eliminate([t for t,k in data]))==10)
    for i,(coeff,_) in enumerate(data):
        t = dict(zip(MONO,coeff))
        a = t[2,2,2]
        b = F(t[1,1,2]-t[0,0,2],3)
        c = -F(t[0,1,2],3)
        h = unpack([int(j==i) for j in range(10)])[0]
        check("pair"+str(i),(a,b,c)==(2*h[2],-2*h[0],-2*h[1]))

    # Use unnormalized cone vectors (2,0,1),(-1,+/-sqrt(3),1).
    # All cubics carry the same factor 1/(5 sqrt(5)).
    values = [[] for _ in range(7)]
    for x,y in ((2,0),(-1,1),(-1,-1)):
        r2 = x*x+3*y*y
        assert r2==4
        # Entries for the y,2xy and sin(3 phi) terms are divided by sqrt(3).
        for row,val in zip(values,(2-r2*3,x*(4-r2),y*(4-r2),
                                  x*x-3*y*y,2*x*y,x**3-9*x*y*y,3*x*x*y-3*y**3)):
            row.append(val)
    for i,(p,r,s) in enumerate(values):
        # cos(2 phi)=(1,-1/2,-1/2), sin(2 phi)=(0,-sqrt(3)/2,sqrt(3)/2).
        b = -F(2*p-r-s,18)
        c = F(r-s,6)
        check("harmonic"+str(i),(b,c)==(-F(2,3)*(i==3),-F(2,3)*(i==4)))
    for i in range(3):
        # Linear mu. For A=3 |n|² mu/2 the tilt contrast vanishes after
        # removing the measured dipole. The axial mean still sees mu_z.
        p = E[i][2]
        check("dipole"+str(i),F(5,8)*(F(17,5)*p-p)==F(3,2)*p)
    # At height 1/2, frequency one has nonzero amplitude on each of
    # the two target azimuthal columns, up to a sign.
    for x,y in ((2,0),(-1,1),(-1,-1)):
        assert x*x-3*y*y==2*x and 2*x*y==-2*y
    check("alias",4*F(1,4)-F(3,4)!=0)
    # Verify h^T M on each abstract kernel by polarization.
    # In upper-entry order h=(v[4],-v[1],v[0]).
    for r,axes in ((1,(0,2,3,5)),(2,(4,1,7,8))):
        basis = [tuple(int(i==j) for i in range(10)) for j in axes]
        for a,b in product(basis,repeat=2):
            h,m,n,t = unpack(add(a,b))
            assert not dot(h,m) and not dot(h,n)
        w = unpack(basis[0])
        check("kernel"+str(r),any(w[0]) and simple(*w))
    return [dict(test=k,passed=v) for k,v in out.items()]


def designs(data):
    histogram = Counter()
    pairs = []

    def audit(name,axes,odd=False,full=False,save=False):
        rows = [row for n in axes for row in reading(data,n,odd)]
        a,b = len(eliminate(rows)),len(eliminate(rows+TARGET))
        assert (a==b)==full
        histogram[name,len(axes),a,b] += 1
        if save:
            pairs.append(witness(name,rows))
    axes = [n for n in product((-1,0,1),repeat=3) if n>(0,0,0)]
    assert len(axes)==13
    for odd in (False,True):
        for k in range(1+(3 if odd else 6)):
            for pts in combinations(axes,k):
                audit("grid_odd" if odd else "grid_A",pts,odd)
    design = [(0,0,1)]
    for x,y,z in ((1,0,1),(0,1,1),(3,4,5)):
        design.extend([(x,y,z),(-x,-y,z)])
    audit("seven",design,full=True)
    for i in range(7):
        audit("omit"+str(i),design[:i]+design[i+1:],save=True)
    audit("axes_odd",E,odd=True,save=True)
    return [dict(design=label,axes=k,rank=a,augmented=b,count=count)
            for (label,k,a,b),count in sorted(histogram.items())],pairs


def save(name,rows):
    with open(name+".csv","w",newline="") as f:
        writer = csv.DictWriter(f,rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    data = [cubic(BASIS[i],BASIS[j]) for i,j in POWER]
    checks = controls(data)
    ranks,witnesses = designs(data)
    save("rank",ranks)
    save("ambiguities",witnesses)
    save("controls",checks)
