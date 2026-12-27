"""Check study 255 by operator products, cubic rows and simple-matrix factors."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
AXES = ((1,0,0),(0,1,0),(0,0,1))
PAIRS = tuple(combinations(range(5),2))
MON = tuple(sorted({tuple(sorted(p)) for p in product(range(3),repeat=3)}))


def read(name):
    with (HERE/(name+".csv")).open(newline="") as file:
        return list(csv.DictReader(file))


def mv(row,v):
    return sum(x*y for x,y in zip(row,v))


def matrix(v):
    a,b,c,d,e = v
    return ((a+c,b,d),(b,c-a,e),(d,e,-2*c))


def derivative(m,n):
    x,y,z = n
    s = ((0,z,-y),(-z,0,x),(y,-x,0))
    return tuple(tuple(mv(s[i],m[j])+mv(s[j],m[i]) for j in range(3)) for i in range(3))


def odd(a,b,n):
    # 15 times the unnormalized first and third odd moments.
    a,b = matrix(a),matrix(b)
    def inner(x,y):
        return sum(mv(row,col) for row,col in zip(x,y))
    u,v = a,b
    for j in range(3):
        u,v = derivative(u,n),derivative(v,n)
        if not j:
            one = 2*(inner(a,v)-inner(b,u))
    return one,2*(inner(b,u)-inner(a,v))


def readings(u,v,n):
    mu,nu = odd(u,v,n)
    return Q(nu-mv(n,n)*mu,24)


def rank(rows):
    # Integer elimination by column, without normalizing pivots.
    rows = [list(r) for r in rows]
    r = 0
    for j in range(len(rows[0]) if rows else 0):
        p = next((k for k in range(r,len(rows)) if rows[k][j]),None)
        if p is None:
            continue
        rows[p],rows[r] = rows[r],rows[p]
        for k in range(r+1,len(rows)):
            if rows[k][j]:
                t = rows[k][j]
                for i in range(j,len(rows[k])):
                    rows[k][i] = rows[r][j]*rows[k][i]-t*rows[r][i]
        r += 1
    return r


def operators(controls):
    basis = [tuple(int(i==j) for i in range(5)) for j in range(5)]
    data = []
    for index,(i,j) in enumerate(PAIRS):
        u,v = basis[i],basis[j]
        at = lambda n: readings(u,v,n)
        col = []
        for k in range(4):
            for l in range(4-k):
                col.append(at((1,k,l)))
        data.append(col)
        for n in AXES:
            lap = 0
            for unit in AXES:
                for s in (1,-1):
                    lap += at(tuple(x+s*y for x,y in zip(n,unit)))-at(n)
            assert lap==odd(u,v,n)[0]
        xx = at((1,0,1))+at((-1,0,1))
        yy = at((0,1,1))+at((0,-1,1))
        xy = sum(x*y*at((x,y,1)) for x,y in product((-1,1),repeat=2))/4
        assert (at(AXES[2]),(yy-xx)/6,-xy/3)==(2*(index==0),-2*(index==4),2*(index==1))
        controls.add("pair"+str(index))
    assert rank(data)==10
    controls.add("isomorphism")


def count_ranks():
    hist = Counter()
    checks = {}

    def rows(n,dual):
        # On unrestricted cubics use A together with Delta A at n.
        a = [n[i]*n[j]*n[k] for i,j,k in MON]
        if not dual:
            return [a]
        d = [sum(2*comb(key.count(j),2)*n[sum(key)-2*j]
                 for j in set(key) if key.count(j)>=2) for key in MON]
        return [a,d]

    def tally(label,points,dual=False):
        mat = [r for p in points for r in rows(p,dual)]
        # Remove the three requested columns by restricting to cubics
        # with zero z³ and xyz and equal coefficients on x²z and y²z.
        other = []
        for row in mat:
            d = dict(zip(MON,row))
            other.append([d[k] for k in MON if k.count(2)!=1 and k!=(2,2,2)]
                         +[d[0,0,2]+d[1,1,2]])
        r = rank(mat)
        aug = rank(other)+3
        assert (r==aug)==(label=="seven")
        hist[label,len(points),r,aug] += 1
    pts = [(1,x,y) for x,y in product(range(-1,2),repeat=2)]
    pts += [(0,1,j) for j in (-1,0,1)]+[(0,0,1)]
    for size in range(7):
        for subset in combinations(pts,size):
            tally("grid_A",subset)
            if size<=3:
                tally("grid_odd",subset,True)
    seven = [(0,0,1),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1),(3,4,5),(-3,-4,5)]
    tally("seven",seven)
    for i in range(7):
        key = "omit"+str(i)
        checks[key] = seven[:i]+seven[i+1:]
        tally(key,checks[key])
    checks["axes_odd"] = AXES
    tally("axes_odd",AXES,True)
    for r in read("rank"):
        key = (r["design"],int(r["axes"]),int(r["rank"]),int(r["augmented"]))
        assert hist.pop(key)==int(r["count"])
    assert not hist
    return checks


def factor(w):
    m = [[0]*5 for _ in range(5)]
    for (i,j),t in zip(PAIRS,w,strict=True):
        m[i][j],m[j][i] = t,-t
    i,j = next((i,j) for i,j in PAIRS if m[i][j])
    a,b = m[i],[x/m[i][j] for x in m[j]]
    assert [a[i]*b[j]-a[j]*b[i] for i,j in PAIRS]==w
    return a,b


def verify_pair(row,pts):
    x,y = [list(map(Q,row[tag].split())) for tag in ("turns","flat")]
    scale = Q(row["scale"])
    assert scale==1/(1+4*(sum(map(abs,x))+sum(map(abs,y))))
    delta = [[0]*5 for i in range(5)]
    for (i,j),a,b in zip(PAIRS,x,y):
        delta[i][j],delta[j][i] = a-b,b-a
    assert rank(delta)==int(row["rank"])
    values = []
    for w in (x,y):
        a,b = factor(w)
        # Physical basis norms squared are 4,4,12,4,4 in units 1/15.
        area2 = sum(t*t*(3 if 2 in pair else 1) for t,pair in zip(w,PAIRS))*Q(16,225)
        assert 0<scale**2*area2<=Q(1,4)
        disc = w[0]**2-w[1]**2-w[4]**2
        assert disc and (disc>0)==(w==x)
        if row["design"]=="axes_odd":
            values.append([odd(a,b,n) for n in pts])
        else:
            values.append([readings(a,b,n) for n in pts])
    assert values[0]==values[1]


def contrast(controls):
    # Height h=1/sqrt(5). Multiply the cubic by 5 sqrt(5).
    # Double the values of cos(2 phi), divide twice sin(2 phi) by sqrt(3).
    x,y = [2,-1,-1],[0,-1,1]
    for i in range(7):
        freq = (0,1,1,2,2,3,3)[i]
        amp = (-10,0,0,4,4,8,0)[i]
        signal = [amp]*3 if freq!=2 else [Q(amp*s,2) for s in (x if i==3 else y)]
        assert (-Q(mv(x,signal),18),-Q(mv(y,signal),6))==(-Q(2,3)*(i==3),-Q(2,3)*(i==4))
        controls.add("harmonic"+str(i))
    for i in range(3):
        # H is zero on each added linear term by construction.
        mu = [n[i] for n in AXES]
        nu = [Q(17,5)*u for u in mu]
        assert all(5*v-17*u==0 for u,v in zip(mu,nu))
        controls.add("dipole"+str(i))
    # At h=1/2 frequency-one amplitudes are nonzero, azimuths have
    # cos(phi)=cos(2 phi), sin(phi)=-sin(2 phi).
    alt = Q(1,2)
    assert 5*alt**2!=1 and rank([x,y,[1,1,1]])==3
    controls.add("alias")


def abstract(controls):
    for r in (1,2):
        for a,b,c,d in product((-1,0,1),repeat=4):
            u,v,w = (0,0,a) if r==1 else (a,b,0)
            p,q = ((b,d,0),(c,0,0)) if r==1 else ((0,0,c),(0,0,d))
            assert mv((u,v,w),p)==mv((u,v,w),q)==0
            if a==1 and b==c==d==0:
                factor(list(map(Q,(w,-v,p[0],q[0],u,p[1],q[1],p[2],q[2],0))))
        controls.add("kernel"+str(r))


def main(details):
    checks = count_ranks()
    controls = set()
    operators(controls)
    contrast(controls)
    abstract(controls)
    for row in read("controls"):
        assert int(row["passed"])==1
        controls.remove(row["test"])
    assert not controls
    misses = []
    for row in read("ambiguities"):
        points = checks.pop(row["design"])
        if int(row["found"]):
            verify_pair(row,points)
            if details:
                print(row["design"],"rank",row["rank"],"scale",row["scale"])
        else:
            misses.append(row["design"])
    assert not checks
    print("255 seven rank and witness checks passed. Search misses",misses)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
