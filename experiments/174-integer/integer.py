"""Study 174. Search balanced ternary probes on the full group family."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIGNS = (1,-1)
GAPS = range(11,19)
PROBE = (1,1,0,1,0,0,0,-1,0,-1,-1)


def save(name,head,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(head.split())
        out.writerows(rows)


def masks():
    for w in range(2,12):
        for middle in product((-1,0,1),repeat=w-2):
            tail = -1-sum(middle)
            if abs(tail)==1:
                yield (1,*middle,tail)


def group(s):
    return (0,3-s,6)


def support(weights):
    return {j for j,q in enumerate(weights) if q}


def edge(weights,g,s,t):
    sites = (*group(s),*(g+j for j in group(t)))
    samples = [0]*g
    for i in sites:
        for j in range(max(0,i-g+1),min(len(weights),i+1)):
            samples[i-j] += weights[j]
    return -sum(v**3 for v in samples)


def survey():
    # Six times the partial score keeps every edge integral.
    counts = defaultdict(lambda:[0]*6)
    good = []
    for w in masks():
        odd = all(a==-b for a,b in zip(w,reversed(w),strict=True))
        key = len(w),len(support(w))
        cnt = counts[key]
        cnt[0] += 1
        cnt[1] += odd
        lam,r = divmod(edge(w,15,1,1),6)
        assert not r
        if not lam:
            continue
        cnt[2] += 1
        if any(edge(w,g,s,s)!=6*s*lam*int(g not in (12,13)) for s in SIGNS for g in GAPS):
            continue
        cnt[3] += 1
        q = edge(w,11,1,-1)
        if any(edge(w,g,s,-s)!=s*q for s in SIGNS for g in GAPS):
            continue
        cnt[4] += 1
        cnt[5] += odd
        code = "".join("0+-"[i] for i in w)
        good.append((*key,code,int(odd),lam))
    return [(*k,*v) for k,v in sorted(counts.items())],good


def standalone(weights,x,n):
    six,r = divmod(-sum(sum(a for j,a in enumerate(weights) if (i+j)%n in x)**3
                        for i in range(n)),6)
    assert not r
    return six


def calibration():
    z = [F(min(2*i+1,255-2*i),128) for i in range(128)]
    p = [t**3*(10-15*t+6*t*t) for t in z]
    a,b,c = (sum(x**j for x in p)/128 for j in (1,2,3))
    G2 = F(11,5)**2/(2*b/9-(2*a/9)**2)
    g = F(3,4000)
    H = F(1,40)**5*(1-g)**3/(1+g)
    scale2 = (6*H*c)**2*G2**3
    assert F(1,10**7)**2<scale2/69**2<F(2,10**7)**2
    assert 2*10**6*2*F(2,10**7)<1
    # The ratio of unit to golden output is 1/r, r=(sqrt(5)-1)/2.
    assert F(1,2)**2*(5-1)==1
    return scale2


def examples():
    for g in GAPS:
        for s in SIGNS:
            yield ("+" if s>0 else "-")+str(g),g,set(group(s)),s*int(g not in (12,13))
    for name,signs,w in (("A",(1,1,1,-1,-1),0),("B",(-1,-1,1,1,1),2)):
        x = {start+j for start,s in zip((0,13,27,41,55),signs,strict=True) for j in group(s)}
        yield name,69,x,w
    yield "outside",27,{0,1,3},""


def probes():
    scale2 = calibration()
    matches = []
    for i,j,k in combinations(sorted(support(PROBE)),3):
        if not {j-i,k-j}&{1,3}:
            matches.append((i,j,k))
    positive = [(1,3,k) for k in (7,9,10)]
    assert sorted(matches)==sorted(positive+[(10-k,7,9) for i,j,k in positive])
    for name,n,x,w in examples():
        z = standalone(PROBE,x,n)
        assert z==(w if w!="" else -1)

        drops = []
        for j in (0,1,3):
            alt = tuple(a if k not in (j,10-j) else 0 for k,a in enumerate(PROBE))
            drops.append(standalone(alt,x,n))
        yield name,n,w,z,*drops,scale2/n**2


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    counts,good = survey()
    save("census","width taps balanced odd nonzero loops valid valid_odd",counts)
    save("filters","width taps weights odd scale",good)
    save("probes","case n W Z drop0 drop1 drop3 K2",probes())
