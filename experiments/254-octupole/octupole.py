"""Study 254. Exact rotation generators, circle currents and hemisphere tests."""
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd


def dot(u, v):
    return sum(x*y for x,y in zip(u,v))


def cross(u,v):
    a,b,c = u
    x,y,z = v
    return b*z-c*y,c*x-a*z,a*y-b*x


def matvec(U,v):
    return tuple(dot(row,v) for row in U)


def mul(U,V):
    cols = list(zip(*V))
    return tuple(tuple(dot(row,col) for col in cols) for row in U)


def combine(U,V,a=1,b=1):
    return tuple(tuple(a*x+b*y for x,y in zip(s,t)) for s,t in zip(U,V))


def inner(U,V):
    return sum(dot(s,t) for s,t in zip(U,V))


def bracket(u,v):
    return u[0]*v[1]-u[1]*v[0]


def skew(K):
    return K[1][2],K[2][0],K[0][1]


def derivative(M,n):
    # Matrix for (n cross r) dot grad applied to r^T M r.
    x,y,z = n
    S = ((0,-z,y),(z,0,-x),(-y,x,0))
    return combine(mul(M,S),mul(S,M),1,-1)


def form(a,b,c,xy=0,xz=0,yz=0):
    return ((a,xy,xz),(xy,b,yz),(xz,yz,c))


D,E,F,G,R = (form(1,-1,0), form(0,0,0,1), form(0,0,0,0,1),
             form(0,0,0,0,0,1), form(1,1,-2))
P,Q0 = D,form(0,1,-1)
ROT = ((3,-4,0),(4,3,0),(0,0,5))
TRANSPOSE = tuple(zip(*ROT))
AXES = ((1,0,0),(0,1,0),(0,0,1))


def tilted(M):
    return mul(mul(ROT,M),TRANSPOSE)


def fields():
    # State is (U+i sqrt(rad) V)/scale, with the common r arguments implicit.
    for (a,U),(b,V) in combinations(zip("DEFGR",(D,E,F,G,R)),2):
        yield a+b,U,V,1,1
    for label,sign in (("+",1),("-",-1)):
        V = combine(Q0,Q0,sign,0)
        for name,U,rad,k in (("pair",P,1,1),("omega",combine(P,Q0,2,1),3,2)):
            yield name+label,U,V,rad,k
            yield name+label+"rot",tilted(U),tilted(V),rad,25*k
    yield "f",combine(D,R,3,2),E,1,1
    yield "g",combine(D,D,3,0),combine(E,R,1,2),1,1


def circle(U,V,n):
    # e=u/sqrt(s), f=v/sqrt(rs). Use denominator 2rs for c,p,q.
    u = cross(n,AXES[2]) if n[:2]!=(0,0) else AXES[0]
    v = cross(n,u)
    r,s = dot(n,n),dot(u,u)
    aa = [r*dot(u,matvec(M,u)) for M in (U,V)]
    bb = [dot(v,matvec(M,v)) for M in (U,V)]
    c = [a+b for a,b in zip(aa,bb)]
    p = [a-b for a,b in zip(aa,bb)]
    q = [2*dot(u,matvec(M,v)) for M in (U,V)]
    # q carries a further sqrt(r).
    return bracket(p,q),bracket(c,q),-bracket(c,p),r,s


def moments(name,U,V,rad,scale):
    norm = Q(2,15)*(inner(U,U)+rad*inner(V,V))
    K = skew(combine(mul(U,V),mul(V,U),1,-1))
    dipole = tuple(Q(8,15)*k/norm for k in K)
    values = {}
    grid = set(product(range(4),repeat=3))
    grid.update((x,y,1) for x,y in product((-1,0,1),repeat=2))
    for n in grid:
        s = derivative(V,n)
        l1 = Q(4,15)*inner(U,s)
        l3 = -Q(4,15)*inner(U,derivative(derivative(s,n),n))
        assert l1/norm==dot(n,dipole)
        values[n] = Q(5,8)*(l3-dot(n,n)*l1)
        assert values[n]==dot(n,K)*dot(n,n)-dot(n,cross(matvec(U,n),matvec(V,n)))
    a = values[0,0,1]

    def angular_even(x,y):
        return (values[x,y,1]+values[-x,-y,1])/2-a

    xx,yy = angular_even(1,0),angular_even(0,1)
    xy = angular_even(1,1)-xx-yy
    # Store the three opposite-azimuth means times 3 sqrt(3) as
    # (rational, coefficient of sqrt(3)), before common normalization.
    p0 = (a+2*xx,0)
    p1 = (a+(xx+3*yy)/2,xy/2)
    p2 = (p1[0],-p1[1])
    b = -Q(2,9)*(p0[0]-(p1[0]+p2[0])/2)
    c = -(p1[1]-p2[1])/3
    j,k,l,r,s = circle(U,V,AXES[2])
    assert (a,b,c)==tuple(Q(t,2) for t in (j,k,l))
    assert (r,s)==(1,1)
    octupole = Q(4,15)*xy/norm
    if name.startswith(("pair","omega")):
        assert not any(dipole)
        expected = -Q(3,2) if rad==1 else -1
        if "-" in name:
            expected = -expected
        if name.endswith("rot"):
            expected *= -Q(7,25)
        assert octupole==expected
    return dict(name=name,N=norm/scale**2,rad=rad,Lx=dipole[0],Ly=dipole[1],
                Lz=dipole[2],O=octupole,A=a/norm,B=b/norm,C=c/norm)


def sign(x):
    return int(x>0)-int(x<0)


def nodes():
    sites = {}
    for r in product((-1,1),repeat=3):
        p,q = matvec(P,r),matvec(Q0,r)
        assert dot(r,p)==dot(r,q)==0
        jac = 4*dot(r,cross(p,q))
        assert jac==12*r[0]*r[1]*r[2]
        sites[r] = sign(jac)
    return sites


def scan(rotated):
    sites = nodes()
    counts = dict(minus=0,zero=0,plus=0,two_nodes=0,four_nodes=0)
    for axis in product(range(-6,7),repeat=3):
        if gcd(*axis)!=1:
            continue
        n = matvec(TRANSPOSE,axis) if rotated else axis
        val = {r:dot(n,r) for r in sites}
        winding = sum(sites[r] for r in sites if val[r]>0)
        num = sum(t==0 for t in val.values())
        x,y,z = sorted(map(abs,n))
        region = sign(x+y-z)
        a,b,c,r,s = circle(P,Q0,n)
        assert sign(r*(a*a-b*b)-c*c)==region
        assert sign(a)==-sign(n[0]*n[1]*n[2])
        if region==0:
            assert num==(4 if not x else 2)
            counts["two_nodes" if num==2 else "four_nodes"] += 1
        else:
            assert not num and winding==(2*sign(a) if region>0 else 0)
            counts[{-2:"minus",0:"zero",2:"plus"}[winding]] += 1
        if axis==(1,1,1):
            assert a and not num and winding==(0 if rotated else -2)
        if not rotated and axis==(3,1,1):
            assert a and not num and not winding
        if not rotated and (x,y,z)==(0,1,1):
            assert a==b==c==0 and num==4
    t = counts["minus"]+counts["plus"]
    total = counts["zero"]+t
    counts["in_range"] = int(25*total<100*t<55*total)
    for name in ("pair+","pair-","omega+","omega-"):
        row = counts.copy()
        if "-" in name:
            row["minus"],row["plus"] = row["plus"],row["minus"]
        yield dict(name=name+("rot" if rotated else ""),**row)


def controls(table):
    output = []

    def record(key,x):
        output.append(dict(test=key,value=x))

    f,g = table["f"],table["g"]
    for k in ("N","Lx","Ly","Lz","A"):
        assert f[k]==g[k]
    for key,U,V,_,_ in fields():
        if key not in ("f","g"):
            continue
        # Project onto D +/- i E and R. No xz or yz terms.
        assert not any(mat[2][i] for mat in (U,V) for i in range(2))
        p = Q(U[0][0]-U[1][1],2)
        q = V[0][1]
        assert U[0][1]==0 and V[0][0]==V[1][1]
        m = table[key]
        weights = [Q(8,15)*((p-q)/2)**2,
                   Q(1,5)*(U[2][2]**2+V[2][2]**2),Q(8,15)*((p+q)/2)**2]
        assert sum(weights)==m["N"]
        for k,w in zip((-2,0,2),weights):
            record(f"{key}_p{k}",w/m["N"])
        assert not m["B"]*m["C"]
        gap = abs(m["A"])-abs(m["B"])-abs(m["C"])
        assert m["A"]>0 and sign(gap)==(1 if key=="f" else -1)
        record(key+"_gap",gap)
        # Test |gap| > (1+4/sqrt(3))/10 by squaring positive terms.
        t = 10*abs(gap)-1
        record(key+"_margin",int(t>0 and 3*t*t>16))
    assert [r["value"] for r in output[:3]]==[r["value"] for r in output[5:8]]
    extremes = []
    for err in product((-1,1),repeat=7):
        p0,p1,p2 = [Q(err[i]+err[i+3],2) for i in range(1,4)]
        # Error squared at unit budget.
        sq = (2*p0-p1-p2)**2/3+(p1-p2)**2
        assert sq<=Q(16,3)
        extremes.append(sq)
    assert max(extremes)==Q(16,3)
    record("corners",len(extremes))
    record("attain",extremes.count(max(extremes)))
    for h in (Q(1,2),Q(2,3)):
        contrast = (Q(3,2)*h*(1-h*h))**2
        assert contrast<Q(1,3)
        record("contrast2_"+str(h),contrast)
    for name,M in (("R",R),("D",D)):
        assert circle(M,form(0,0,0),AXES[2])[:3]==(0,0,0)
        record("nodes_"+name,4 if M[0][0]*M[1][1]<0 else 0)
    return output


def save(name,rows):
    with open(name+".csv","w",newline="") as f:
        writer = csv.DictWriter(f,rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    rows = [moments(*item) for item in fields()]
    directions = [row for rotated in (False,True) for row in scan(rotated)]
    tests = controls({r["name"]:r for r in rows})
    save("moments",rows)
    save("normals",directions)
    save("controls",tests)
