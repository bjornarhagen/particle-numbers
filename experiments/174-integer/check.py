"""Independent complete-cycle and finite-alphabet checks for 174."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name,head):
    with (HERE/(name+".csv")).open() as stream:
        r = csv.reader(stream)
        assert next(r)==head.split()
        return list(r)


def words(width,k):
    # Choose nonzero slots, then choose which of them carry each sign.
    for internal in combinations(range(1,width-1),k-2):
        support = {0,width-1,*internal}
        for negative in combinations(sorted(support-{0}),k//2):
            yield support-set(negative),set(negative)


def score(plus,minus,n,marks):
    counts = [0]*n
    for j in marks:
        for p in plus:
            counts[(j-p)%n] += 1
        for p in minus:
            counts[(j-p)%n] -= 1
    x = sum(y*(y-1)*(y+1) for y in counts)
    assert not x%6 and not sum(counts)
    return -x//6


def cycle(p,q,a,b):
    x = (0,2,6,a,a+4,a+6)
    return score(p,q,a+b,x)


def singles(p,q):
    for n in range(11,19):
        for s in (1,-1):
            v = score(p,q,n,(0,3-s,6))
            yield n,s,v,s*(n in (11,14,15,16,17,18))


def candidates():
    census = {}
    valid = []
    for width in range(2,12):
        for k in range(2,width+1,2):
            linear = odd = calibrated = loops = accepted = skew = 0
            for p,q in words(width,k):
                linear += 1
                rev = p=={width-1-h for h in q}
                odd += rev
                lam = score(p,q,15,(0,2,6))
                if not lam:
                    continue
                calibrated += 1
                if any(v!=lam*t for n,s,v,t in singles(p,q)):
                    continue
                loops += 1
                # Alternating signs give total W=0. Fix one spacing
                # at eleven and vary the other to force both directions.
                if any(cycle(p,q,k,11) or cycle(p,q,11,k) for k in range(11,19)):
                    continue
                accepted += 1
                skew += rev
                code = "".join("+" if j in p else "-" if j in q else "0" for j in range(width))
                valid.append([str(width),str(k),code,str(int(rev)),str(lam)])
                assert k>=6 and width>9
                if rev:
                    assert width==11
            assert linear==comb(width-2,k-2)*comb(k-1,k//2)
            census[width,k] = (linear,odd,calibrated,loops,accepted,skew)
    table = read("census","width taps balanced odd nonzero loops valid valid_odd")
    assert table==[list(map(str,(*k,*v))) for k,v in sorted(census.items())]
    assert sorted(valid)==sorted(read("filters","width taps weights odd scale"))
    assert ["11","6","++0+000-0--","1","1"] in valid
    return sum(r[0] for r in census.values()),len(valid)


def gain(n):
    Q = [F(t**3*(10*128**2-15*t*128+6*t*t),128**5) for t in range(1,128,2)]
    b = sum(y*y for y in Q)/64
    u = sum(y**3 for y in Q)/64
    G2 = F(121,25)/(2*b/9-F(1,81))
    H = F(3997,4000*40)**3*F(4000,1600*4003)
    return 36*H*H*G2**3*u*u/(n*n)


def probes():
    cases = {}
    p,q = {0,1,3},{7,9,10}
    for n,s,v,t in singles(p,q):
        label = ("+" if s==1 else "-")+str(n)
        cases[label] = n,(0,3-s,6),t
    cases["A"] = 69,(0,2,6,13,15,19,27,29,33,41,45,47,55,59,61),0
    cases["B"] = 69,(0,4,6,13,17,19,27,29,33,41,43,47,55,57,61),2
    cases["outside"] = 27,(0,1,3),""
    for row in read("probes","case n W Z drop0 drop1 drop3 K2"):
        n,x,target = cases.pop(row[0])
        z = score(p,q,n,x)
        assert z==(target if row[0]!="outside" else -1)
        vals = [score(p-{j},q-{10-j},n,x) for j in (0,1,3)]
        assert row[1:]==list(map(str,(n,target,z,*vals,gain(n))))
    assert not cases
    for j in (0,1,3):
        a,b = p-{j},q-{10-j}
        value = score(a,b,15,(0,2,6))
        assert not value or any(v!=t*value for n,s,v,t in singles(a,b))
    assert F(1,10**14)<gain(69)<F(4,10**14)
    assert 4*gain(69)<F(1,4*10**12)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    total,found = candidates()
    probes()
    print("174 checked",total,"balanced lists and",found,"successful filters")
