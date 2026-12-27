"""Study 264. Rebuild from 261 and check by weighted axial contractions."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def array(a,b,c,d,e,f):
    return tuple(tuple(map(F,row)) for row in ((a,d,e),(d,b,f),(e,f,c)))


def direct(strength):
    return [(array(-k,0,k,1,0,0),array(1,-1,0,0,0,0))
            for k in (strength,-strength)]


def mirror(A):
    return tuple(tuple((1 if i*j or i==j else -1)*u for j,u in enumerate(row))
                 for i,row in enumerate(A))


def tilted(p,H,K,L,eps=1,drop=False):
    d = 2*p-1
    tau = (1-(d/p)**2)/3
    j = K*L/H+eps*d/p**2
    a = p*j+2*eps*tau
    R = array(p*L,-d*L,(p-1)*p*(1-p)*L,
              -d*L/H-eps*K/p,0 if drop else 1,0 if drop else H)
    S = array(a,j-2*a,p*(1-p)*(a-j),eps*H/p,0,0 if drop else K)
    return [(R,S),(mirror(R),tuple(tuple(-x for x in row) for row in mirror(S)))]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(A,n):
    return [dot(row,n) for row in A]


def disc(state,target):
    x,y,z = target
    def coeff(M):
        def at(v):
            return dot(v,mv(M,v))
        a,b = at((-y,x,0)),at((-z,0,x))
        return (a+b)/2,(a-b)/2,(at((-y-z,x,x))-a-b)/2

    u,v = [coeff(M) for M in state]
    w = [u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3)]
    return w[0]**2-w[1]**2-w[2]**2


def projection(state,n,g):
    # Use a metric G=diag(1,1,g). Carrier of a pair split is
    # sqrt(g * n^T G n), so the comparisons are rational.
    R,S = state
    G = F(1),F(1),g
    normal = [a*b for a,b in zip(G,n)]
    N = dot(normal,n)
    u,v = mv(R,n),mv(S,n)
    def weight(x,y):
        return sum((a*a+b*b)/t for a,b,t in zip(x,y,G))
    def axial(x,y):
        cross = [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
        return 4*dot(normal,cross)
    assert all(sum(M[j][j]/G[j] for j in range(3))==0 for M in state)
    total = sum(weight(a,b)/t for a,b,t in zip(R,S,G))
    spin = sum(axial(a,b)/t for a,b,t in zip(R,S,G))
    k = (dot(u,n)**2+dot(v,n)**2)/N**2
    mid = 3*k/2
    one = 2*(weight(u,v)/N-k)
    split = axial(u,v)/N
    assert total>0
    return mid,one,split,total-mid-one,(spin-split)/2


def discs(pair,target):
    return [disc(M,target) for M in pair]


def verify(name,target,p,d,method,choices,build,tests,rows):
    test = tests.pop(name)
    assert test["test"]==method
    for turn in range(choices):
        pair = build(turn,False)
        a,b = discs(pair,target)
        if a*b<0:
            break

    m,n = discs(build(turn,True),target)
    status = (min(m,n)>0 if method in ("quarter","k0")
              else m*n==0 if method=="nodal" else m==n==0)
    assert F(test["left"])==m and F(test["right"])==n
    assert int(test["passes"])==status
    assert int(test["steps"])==turn
    if method=="nodal":
        assert not test["success"]
        return
    assert int(test["success"])==(a*b<0)
    if a*b>=0:
        return
    g = p*(1-p) if p else F(1)
    for j,v in enumerate(((0,1,0),(0,0,1),(0,3,4),d)):
        row = rows.pop((name,j))
        assert (F(row["p"]) if p else row["p"])==p
        assert tuple(F(row[t]) for t in ("x","y","r"))==target
        assert F(row["left"])==a and F(row["right"])==b
        values = tuple(F(row[t]) for t in ("zero","sum1","split1","sum2","split2"))
        for M in pair:
            assert projection(M,v,g)==values,(name,j)


def generic(tests,rows):
    targets = [(1,2,1),(1,2,2),(1,2,3),(3,4,1),(1,-1,1),(2,-1,-4),(3,4,5)]
    for i,d in enumerate(((3,0,4),(1,0,0))):
        for j,(x,y,z) in enumerate(targets):
            tie = x*x+y*y==z*z
            n = max(abs(x*x+y*y-z*z),abs(2*x*y))
            value = F(2*z*z,n)
            def build(turn,control):
                return direct(value/4 if control and not tie else value)
            verify(f"ordinary{i}_{j}",(x,y,z),"",d,"nodal" if tie else "quarter",
                   1,build,tests,rows)


def exceptional(tests,rows):
    roots = (F(1,17),F(1,5),F(1,4),F(1,3),F(1,2),F(4,5),F(16,17))
    for i,p in enumerate(roots):
        d = 1-p,0,1
        def build(step,ctrl):
            return tilted(p,F(2**step),0,0,drop=ctrl)
        verify(f"flat{i}",(3,4,0),p,d,"drop",21,build,tests,rows)
        if p!=F(1,4):
            x,y,z = ((1,1,F(2,3)) if p==F(1,3) else
                     (3,4,F(20,17)) if 17==p.denominator else
                     (3,4,F(5,2)) if p==F(1,2) else (3,4,F(2)))
            assert (x*x+y*y)*p*(1-p)==z*z
            verify(f"cone{i}",(x,y,z),p,d,"drop",21,build,tests,rows)

        for j,k in enumerate((-2,-1,F(-1,2),F(1,2),2)):
            if p!=F(1,4):
                label = "eps0"
                def side(step,ctrl):
                    return tilted(p,F(1),1,0,F(int(not ctrl),2**step))
            elif k!=-1:
                label = "L0"
                def side(step,ctrl):
                    return tilted(p,F(1,2),0,F(int(not ctrl),2**step))
            else:
                label = "k0"
                def side(step,ctrl):
                    return tilted(p,F(3,2),0 if ctrl else F(-57,128),-2)
            verify(f"side{i}_{j}",(1,0,p*k),p,d,label,1 if label=="k0" else 21,
                   side,tests,rows)


def main(details):
    cases = read("cases")
    controls = read("controls")
    rows = {(r["name"],int(r["axis"])):r for r in cases}
    tests = {r["name"]:r for r in controls}
    assert len(rows)==len(cases) and len(tests)==len(controls)
    generic(tests,rows)
    exceptional(tests,rows)
    assert not rows and not tests
    if details:
        failures = [r["name"] for r in controls if "0" in (r["success"],r["passes"])]
        print(f"264 checked {len(cases)} axis comparisons and {len(controls)} controls")
        print("      longest search",max(int(r["steps"]) for r in controls),
              "misses",failures)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    main(parser.parse_args().details)
