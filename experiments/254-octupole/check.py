"""Independent monomial and cubic checks of study 254."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
BASIS = ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
X,Y,Z = range(3)
AXES = ((1,0,0),(0,1,0),(0,0,1))


def forms():
    polys = {"D":(1,-1,0,0,0,0),"E":(0,0,0,2,0,0),
             "F":(0,0,0,0,2,0),"G":(0,0,0,0,0,2),"R":(1,1,-2,0,0,0)}
    for a,b in combinations(polys,2):
        yield a+b,polys[a],polys[b],1,1

    def turn(p):
        a,b,c = p[:3]
        return 9*a+16*b,16*a+9*b,25*c,24*(a-b),0,0

    for state,u,t,w in (("pair",polys["D"],1,1),("omega",(2,-1,-1,0,0,0),3,2)):
        for label,s in (("+",1),("-", -1)):
            v = (0,s,-s,0,0,0)
            yield state+label,u,v,t,w
            yield state+label+"rot",turn(u),turn(v),t,25*w
    yield "f",(5,-1,-4,0,0,0),(0,0,0,2,0,0),1,1
    yield "g",(3,-3,0,0,0,0),(2,2,-4,2,0,0),1,1


def mean(u,v):
    # 15 times the sphere average, including diagonal cross terms.
    return (sum(u[:3])*sum(v[:3])+2*sum(u[i]*v[i] for i in range(3))+
            sum(u[i]*v[i] for i in range(3,6)))


def grad(p,n):
    x,y,z = n
    a,b,c,d,e,f = p
    return 2*a*x+d*y+e*z,2*b*y+d*x+f*z,2*c*z+e*x+f*y


def generator(p,axis):
    out = [0]*6
    j,k = (axis+1)%3,(axis+2)%3
    for term,(l,m) in zip(p,BASIS):
        for i,h in ((l,m),(m,l)):
            if i!=axis:
                pair = tuple(sorted((h,k if i==j else j)))
                out[BASIS.index(pair)] += -term if i==j else term
    return tuple(out)


def det(a,b,c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def cubic(u,v,norm):
    def expectation(seq):
        x,y = u,v
        for i in seq:
            x,y = generator(x,i),generator(y,i)
        k = (-1)**(len(seq)//2)
        return F(k*(mean(u,y)-mean(v,x)),norm)

    L = tuple(expectation([i]) for i in range(3))
    ops = {ijk: expectation(ijk) for ijk in product(range(3),repeat=3)}
    octupole = sum(ops[w] for w in permutations((0,1,2)))/6
    t = {key:F(5,8)*(value-(L[key[2]] if key[0]==key[1] else 0))
         for key,value in ops.items()}
    k = [sum(det(e,grad(u,q),grad(v,q)) for q in AXES) for e in AXES]
    assert L==tuple(F(2*s,norm) for s in k)
    for n in product(range(4),repeat=3):
        rhs = sum(n[i]*k[i] for i in range(3))*sum(x*x for x in n)
        rhs -= det(n,grad(u,n),grad(v,n))
        assert sum(c*n[i]*n[j]*n[l] for (i,j,l),c in t.items())==F(15*rhs,4*norm)
    return L,octupole,t


def means(t):
    # Pair mean * 6 sqrt(3) at (a,b sqrt(3),sqrt(2))/sqrt(6),
    # a,b=(2,0),(1,1),(-1,1). Split rational and radical parts.
    pairs = []
    for x,y in ((2,0),(1,1),(-1,1)):
        s,w = 0,0
        for key,c in t.items():
            if key.count(Z)==3:
                s += 2*c
            if key.count(Z)==1:
                if key.count(X)==2:
                    s += x*x*c
                elif key.count(Y)==2:
                    s += 3*y*y*c
                else:
                    w += x*y*c
        pairs.append((s,w))
    (p,h),(q,j),(r,k) = pairs
    assert h==0 and j+k==0 and q==r
    return t[Z,Z,Z],(q+r-2*p)/18,(k-j)/6


def read(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        rows = list(csv.DictReader(f))
    key = next(iter(rows[0]))
    result = {row.pop(key):row for row in rows}
    assert len(rows)==len(result)
    return result


def check_moments():
    rows = read("moments")
    for name,u,v,rad,w in forms():
        norm = mean(u,u)+rad*mean(v,v)
        dip,o,t = cubic(u,v,norm)
        a,b,c = means(t)

        def pair(i,j):
            return F(15*(u[i]*v[j]-v[i]*u[j]),norm)

        assert (a,b,c)==((pair(0,3)-pair(1,3))/2,-pair(2,3)/2,pair(0,1))
        if name.startswith(("pair","omega")):
            assert not any(dip)
            expected = F(3,2) if name.startswith("pair") else F(1)
            if name.endswith("rot"):
                expected *= -F(7,25)
            assert o==(expected if "-" in name else -expected)
        expected = [F(norm,15*w*w),rad,*dip,o,a,b,c]
        assert list(map(F,rows[name].values()))==expected, name
    assert len(rows)==20
    return rows


def check_grid(rows):
    nodes = {}
    for x,y,z in product((1,-1),repeat=3):
        j = det((x,y,z),(2*x,-2*y,0),(0,2*y,-2*z))
        assert j==12*x*y*z
        nodes[x,y,z] = x*y*z
    missed = []
    for rot in ("","rot"):
        counts = {2:0,0:0,-2:0,1:0,3:0}
        for i,j,k in product(range(-6,7),repeat=3):
            if gcd(gcd(i,j),k)!=1:
                continue
            x,y,z = (3*i+4*j,-4*i+3*j,5*k) if rot else (i,j,k)
            dist = {p:x*p[0]+y*p[1]+z*p[2] for p in nodes}
            boundary = sum(t==0 for t in dist.values())
            region = abs(x)+abs(y)+abs(z)-2*max(abs(x),abs(y),abs(z))
            # For A proportional to xyz the squared difference of the
            # eigenvalues of its planar Hessian gives 36 H^2.
            n2 = x*x+y*y+z*z
            xyz = x*y*z
            # tr(D^2)=2 n2, |Dn|^2=4 sum x²y², n^T D n=6xyz.
            h2 = 4*n2**3-16*n2*(x*x*y*y+y*y*z*z+z*z*x*x)+36*xyz**2
            disc = 36*xyz**2-h2
            assert (disc>0,disc==0)==(region>0,region==0)
            if boundary:
                assert not region and boundary in (2,4)
                counts[boundary-1] += 1
                if boundary==4:
                    assert h2==xyz==0
                continue
            assert region
            w = sum(nodes[p] for p,s in dist.items() if s>0)
            assert w==(0 if region<0 else (2 if xyz<0 else -2))
            counts[w] += 1
            if (i,j,k)==(1,1,1):
                assert xyz and w==(0 if rot else -2)
            if not rot and (i,j,k)==(3,1,1):
                assert xyz and w==0
        both = counts[-2]+counts[2]
        hit = int(4*both>counts[0]+both and 20*both<11*(counts[0]+both))
        for pair,s in product(("pair","omega"),(1,-1)):
            name = pair+("+" if s>0 else "-")+rot
            vals = [counts[-2*s],counts[0],counts[2*s],counts[1],counts[3],hit]
            assert list(map(int,rows[name].values()))==vals
            if not hit:
                missed.append(name)
    assert len(rows)==8
    return missed


def check_controls(rows):
    controls = {k:F(r["value"]) for k,r in read("controls").items()}
    expected = {}
    for name,w,b,c in (("f",2,4,0),("g",0,0,12)):
        raw = [8,48,32]
        for k,x in zip((-2,0,2),raw):
            expected[f"{name}_p{k}"] = F(x,sum(raw))
        values = tuple(F(rows[name][key]) for key in ("Lx","Ly","Lz","A","B","C"))
        factor = F(15,88)
        assert values==(0,0,F(6,11),6*factor,b*factor,c*factor)
        g = (6-b-c)*factor
        assert (2 if g>0 else 0)==w
        expected[name+"_gap"] = g
        expected[name+"_margin"] = int(abs(g)>F(1,10) and (abs(g)-F(1,10))**2>F(4,75))
    hits = 0
    for mask in range(128):
        # A sum of six doubled-angle unit vectors with independent signs.
        a = [1 if mask>>i&1 else -1 for i in range(6)]
        s = sum(a[i]*a[j]*(2 if (i-j)%3==0 else -1)
                for i,j in product(range(6),repeat=2))
        assert s<=32
        hits += s==32
    assert hits
    expected.update(corners=128,attain=hits,nodes_R=0,nodes_D=4)
    for h,v in (("1/2",F(9,16)),("2/3",F(5,9))):
        assert 3*v*v<1
        expected["contrast2_"+h] = v*v
    assert controls==expected
    return [k for k,v in expected.items() if k.endswith("_margin") and not v]


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    args = parser.parse_args()
    states = check_moments()
    grids = read("normals")
    missed = check_grid(grids)+check_controls(states)
    if args.details:
        print("P+iQ",grids["pair+"],"rotated",grids["pair+rot"])
        print("matched distributions",states["f"],states["g"])
    print("254 octupole checked 20 states and 8 direction counts. Misses",missed)
