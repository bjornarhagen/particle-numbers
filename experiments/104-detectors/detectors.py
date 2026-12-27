"""Compare local sensor responses with the signed contribution of eight words."""
from collections import Counter
import csv
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
WORDS = ("id family p q ell n X Y fixed middle first pair_error exceptions "
         "probe_error at_least_1 at_least_2 at_least_3 parity assignments "
         "monotone low high")
FILTERS = ("id kernel total a b c s linear square cube quartic even4 "
           "predicted_cube predicted_quartic mean_gap")
CA = "id rule symmetric before prediction X Y first last"


class Case(NamedTuple):
    family: str
    p: int
    q: int
    ell: int
    X: tuple
    Y: tuple
    fixed: tuple
    middle: tuple

    @property
    def n(self):
        return self.p*self.q*self.ell


def cases():
    for ell in (3,5,7,11):
        X,Y = (tuple(sorted([0,6,12]+list(range(offset,9*ell,9)))) for offset in (1,7))
        yield Case("sparse",3,3,ell,X,Y,(),(4,))
    params = list(product((3,5,7),repeat=3))
    params.extend([(9,9,3),(11,5,3),(13,3,5),(15,7,3),(17,3,3)])
    for p,q,ell in params:
        m,n = p*q,p*q*ell
        A = set(range(0,2*m,2*p))
        B = {k for k in range(n) if k%p and (k//p%q in range(0,q-1,2)
             or (k//p%q==q-2 and k%p%2))}
        X,Y = (tuple(sorted(A | {(b+shift)%n for b in B})) for shift in (0,p))
        yield Case("general",p,q,ell,X,Y,tuple(range(1,p,2)),tuple(range(2,2*p,2)))
    yield Case("mirror",3,3,4,(0,2,4,6,9,20,22,33),(0,2,4,7,13,16,18,20),(),(2,4))


def packed(points):
    return " ".join(map(str,points))


def binary(points,n):
    return tuple(int(i in points) for i in range(n))


def windows(x,k):
    row = x+x
    return Counter(row[j:j+k] for j in range(len(x)))


def probes(case):
    result = []
    for left,middle,right in product((0,1),repeat=3):
        marks = list(case.fixed)
        if left:
            marks.append(0)
        if middle:
            marks.extend(case.middle)
        if right:
            marks.append(2*case.p)
        result.append((binary(marks,2*case.p+1),(-1)**(3-left-middle-right)))
    return tuple(result)


def difference(x,y):
    result = x.copy()
    result.subtract(y)
    return {word:d for word,d in result.items() if d}


def binary_tests(case,diffs):
    target = probes(case)
    errors = difference(Counter(diffs),Counter(dict(target)))
    # Read just three bits. The middle choice is one representative of the group.
    out = [0]*4
    for word,gap in diffs.items():
        s = word[0]+word[max(case.middle)]+word[-1]
        for k in range(3):
            out[k] += gap*(s>k)
        out[3] += gap*(s%2)
    bounds,all_gaps = [],Counter()
    for table in product((0,1),repeat=8):
        gap = sum(table[i]*diffs.get(w,0) for i,(w,_) in enumerate(target))
        all_gaps[gap] += 1
        if all(table[i]<=table[i|j] for i in range(8) for j in (1,2,4)):
            bounds.append(gap)
    counts = packed(all_gaps[k] for k in range(-4,5))
    return (sum(map(abs,errors.values())),*out,counts,len(bounds),min(bounds),max(bounds))


def study_words(index,case):
    p,n = case.p,case.n
    x,y = (binary(S,n) for S in (case.X,case.Y))
    pair_error = max(abs(sum(x[i]*x[(i+k)%n]-y[i]*y[(i+k)%n] for i in range(n)))
                     for k in range(n))
    first = 0
    for k in range(1,2*p+2):
        X,Y = windows(x,k),windows(y,k)
        if X!=Y and not first:
            first = k
    diffs = difference(X,Y)
    desc = " ".join(str(d)+":"+"".join(map(str,w)) for w,d in sorted(diffs.items()))
    row = (index,case.family,p,case.q,case.ell,n,packed(case.X),packed(case.Y),
           packed(case.fixed),packed(case.middle),first,pair_error,desc,*binary_tests(case,diffs))
    return row,X,Y


def kernels(case):
    p = case.p
    taps = range(2*p+1)
    yield "uniform", [1 for _ in taps]
    yield "half", [2**j for j in taps]
    yield "reverse", [2**(2*p-j) for j in taps]
    yield "motion", [comb(p,j//2) if j%2==0 else 0 for j in taps]
    keep = (0,max(case.middle),2*p)
    for label,omit in zip(("matched","no_left","no_middle","no_right"),(-1,*keep)):
        yield label, [int(j in keep and j!=omit) for j in taps]


def study_filters(index,case,X,Y):
    for label,weights in kernels(case):
        a,b,c = weights[0],sum(weights[j] for j in case.middle),weights[-1]
        s = sum(weights[j] for j in case.fixed)
        moments = [0]*5
        for histogram,sign in ((X,1),(Y,-1)):
            for word,freq in histogram.items():
                v = sum(w*t for w,t in zip(weights,word))
                for k in range(4):
                    moments[k] += sign*freq*v**(k+1)
                moments[4] += sign*freq*(2*v-(2*s+a+b+c))**4
        total = sum(weights)
        mean_gap = moments[2]/(case.n*total**3)
        yield (index,label,total,a,b,c,s,*moments,6*a*b*c,12*a*b*c*(2*s+a+b+c),mean_gap)


@lru_cache(None)
def forecast(rule,tests):
    """Run the rule on eight isolated words and keep only the center."""
    count = 0
    for w,sign in tests:
        while len(w)>1:
            w = tuple((rule>>(4*a+2*b+c))&1 for a,b,c in zip(w,w[1:],w[2:]))
        count += sign*w[0]
    return count


def step(row,n,mask,ones):
    """Update an entire periodic row as a single bitset."""
    left = ((row<<1)&mask) | (row>>(n-1))
    right = (row>>1) | ((row&1)<<(n-1))
    updated = 0
    for j in ones:
        updated |= (left if j&4 else mask^left) & (row if j&2 else mask^row) & (
            right if j&1 else mask^right)
    return updated


def study_ca(index,case):
    p,n = case.p,case.n
    mask = 2**n-1
    X,Y = (sum(2**i for i in S) for S in (case.X,case.Y))
    tests = probes(case)
    for rule in range(256):
        ones = {k for k in range(8) if rule>>k&1}
        symmetric = all((k in ones)==(int(f"{k:03b}"[::-1],2) in ones) for k in range(8))
        prediction = forecast(rule,tests)
        x,y = X,Y
        gaps = [x.bit_count()-y.bit_count()]
        for t in range(1,2*p+2):
            x,y = step(x,n,mask,ones),step(y,n,mask,ones)
            gaps.append(x.bit_count()-y.bit_count())
            if t==p:
                contact = x.bit_count(),y.bit_count()
        first = next((t for t,gap in enumerate(gaps) if gap),-1)
        yield (index,rule,int(symmetric),max(map(abs,gaps[:p])),prediction,*contact,first,gaps[-1])


def table(file,fields):
    out = csv.writer(file,lineterminator="\n")
    out.writerow(fields.split())
    return out


def main():
    with (HERE/"words.csv").open("w",newline="") as a, \
         (HERE/"filters.csv").open("w",newline="") as b, \
         (HERE/"ca.csv").open("w",newline="") as c:
        words,filters,ca = table(a,WORDS),table(b,FILTERS),table(c,CA)
        for index,case in enumerate(cases()):
            row,X,Y = study_words(index,case)
            words.writerow(row)
            filters.writerows(study_filters(index,case,X,Y))
            ca.writerows(study_ca(index,case))
            print("104  detector pair",index,case.family,case.n,flush=True)


if __name__=="__main__":
    main()
