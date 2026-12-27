"""Study 270. Intersect the phase interval with the mean-zero constraint."""
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product


def sgn(x):
    return (x>0)-(x<0)


def compare(a,b,h):
    """Sign of a+b sqrt(h)."""
    if not b or not h or a*b>=0:
        return sgn(a) or (sgn(b) if h else 0)
    return sgn(a)*sgn(a*a-b*b*h)


def labels(turn,zero,node,D):
    bits = ["+" if D>0 else "-"] if turn else []
    if zero:
        bits.append("0")
    if node:
        bits.append("N")
    return "".join(bits) or "X"


def signs(P):
    A,U,Z,V,B = P   # A and B here are probabilities
    S,D = A+B,A-B
    assert sum(P)==1 and min(P)>=0 and U-V==-2*D
    k,q = 6*Z,2*Z/3   # squared quantities
    if not D:
        return labels(False,q>0,q<=4*A,D)
    h = 4*A*B
    f = U*(k+4*A)-V*(k+4*B)
    c = 16*k*(U*U*A+V*V*B)-f*f
    cut = 16*k*U*V
    if compare(c,cut,h)<0:
        return "X"
    t = D*D-q*S
    low = compare(t,-q,h)
    high = compare(t,q,h) if compare(c,-cut,h)>=0 else sgn(t*cut+q*c)
    assert low<=high
    return labels(high>0,low<0,low<=0<=high,D)


def reverse(out):
    return out.translate(str.maketrans("+-","-+"))


def compare_cuts(P,result):
    A,U,Z,V,B = P
    S,D = A+B,A-B
    margin = (1-4*Z)*(2*(U+V)-S+3*Z)-9*D*D

    if result!="X" and D and min(P)>0:
        q,h = 2*Z/3,4*A*B
        assert ("0" in result)==(compare(q-S,1,h)>0)
        turn = compare(S-q,1,h)>0 and margin>0
        assert ("+" in result or "-" in result)==turn
    if result!="X" and U+V+4*S==2 and D:
        assert ("0" in result and len(result.strip("N0"))>0)==(
            9*D*D<min(4*Z,1-4*Z))
    return margin


def grid():
    M = 48
    counts = Counter()
    rows = []
    for a,b in product(range(M+1),repeat=2):
        for z in range(M-a-b+1):
            u2 = M-a-b-z-2*(a-b)
            if u2%2:
                continue
            u = u2//2
            v = u+2*(a-b)
            if min(u,v)<0:
                continue
            raw = a,u,z,v,b
            P = tuple(F(i,M) for i in raw)
            outcome = signs(P)
            assert reverse(outcome)==signs(P[::-1])
            compare_cuts(P,outcome)
            rows.append(dict(p2=a,p1=u,p0=z,m1=v,m2=b,result=outcome))
            if min(raw)>0 and a!=b:
                tag = outcome.replace("N","").replace("-","+")
                counts[tag] += 1
            if 4*b==6*z and a!=b:
                counts["swap"] += 1
    return rows,counts


def tests(counts):
    for which,key in zip(("reject","turn","none","both","swap"),("X","+","0","+0","swap")):
        n = counts[key]
        yield dict(test=which,value=n,expected="positive",passed=int(n>0))
    for i,raw in enumerate(((1,0,0,2,0),(6,0,2,6,3),(25,0,6,32,9))):
        P = tuple(F(v,sum(raw)) for v in raw)

        want = ("+","+0N","+N")[i]
        assert P[1]==0 and P[3]>0 and 6*P[2]==4*P[4]
        # With w=i sqrt(V) exp(-i gamma/2), the two nonzero
        # transverse terms share a phase and cancel identically.
        for j in (0,1):
            Q = P[::-1] if j else P
            value = signs(Q)
            assert compare_cuts(Q,value)==0
            if i:
                a,_,z,_,b = Q
                h,q = 4*a*b,2*z/3
                T = (a-b)**2-q*(a+b)
                assert compare(T,q,h)==1
                assert compare(T,-q,h)==(-1 if i==1 else 0)
            expected = reverse(want) if j else want
            yield dict(test=f"miss{i}_{j}",value=value,expected=expected,
                       passed=int(value==expected))

    pairs = (("9/80","133/6480"),("1/8","1/18"),("1/8","1/36"),("32/121","27/1331"))
    for i,(a,b) in enumerate(pairs):
        z,d = F(a),F(b)
        assert (1-2*z)**2>9*d and (1+z)**2>9*d
        for j in (1,-1):
            turn = 9*d<1-4*z
            zero = 9*d<4*z
            node = 9*d<=min(4*z,1-4*z)
            value = labels(turn,zero,node,j)
            expected = ("+0N","N","+0N","0")[i]
            if j<0:
                expected = reverse(expected)
            yield dict(test=f"cyclic{i}_{j}",value=value,expected=expected,
                       passed=int(value==expected))


if __name__=="__main__":
    rows,counts = grid()
    for name,data in (("tests",rows),("controls",list(tests(counts)))):
        with open(name+".csv","w",newline="") as f:
            w = csv.DictWriter(f,data[0],lineterminator="\n")
            w.writeheader()
            w.writerows(data)
