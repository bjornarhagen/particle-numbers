"""Audit 135 with an endpoint recurrence, bin intersections and a derivative bound."""
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import pairwise
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LOW = 16440139708703643547
SCALE = 1<<64
TESTS = (("seventh",1,7),("third",1,3),("half",1,2),("three_quarters",3,4),
         ("nine_tenths",9,10),("uniform",1,1),("near_peak",LOW,SCALE))


def read(file):
    with (HERE/file).open() as stream:
        yield from csv.DictReader(stream)


def rotations(x):
    for _ in range(27):
        yield x
        x = (x>>1)+((x&1)<<26)


def representative(*marks):
    return min(rotations(sum(1<<i for i in marks)))


LONG = representative(0,4,8,13,18,22),representative(0,4,8,13,17,22)
SEVEN = representative(0,1,6,10,12,19),representative(0,6,7,12,16,25)


def masks():
    word = [0]*28
    def visit(i,d,m,x):
        if m<0 or m>28-i:
            return
        if i==28:
            if 27%d==0:
                yield x
            return
        bit = word[i-d]
        for b in range(bit,2):
            word[i] = b
            yield from visit(i+1,d if b==bit else i,m-b,2*x+b)
    rings = list(visit(1,1,6,0))
    assert len(rings)==10966 and sorted(set(rings))==rings
    assert all(x.bit_count()==6 and min(rotations(x))==x for x in rings)
    assert sum(len(set(rotations(x))) for x in rings)==comb(27,6)
    return rings


def history(rings,p,q):
    # From 134, rescale P_t by q^(3t-3), then count marked triples
    # involving both ends. The two repeated positions use only pair counts.
    gains = [[p**(w-j)*q**j for j in range(w+1)] for w in range(18)]
    den = [27*sum(row)**3 for row in gains]
    mult = [3*(p*q)**w for w in range(18)]
    a,b = p**3+q**3,(p*q)**3
    for x in rings:
        r = list(rotations(x))
        v = [0,6]
        for w in range(1,18):
            both = x&r[w]
            s = gains[w]
            t = both.bit_count()*(s[0]+s[-1])
            t += 2*sum(s[j]*(both&r[j]).bit_count() for j in range(1,w))
            v.append(a*v[-1]-b*v[-2]+mult[w]*t)
        yield x,v[1:],den


def contenders(values,den,threshold):
    # Bit i represents mask i. Intersect all pairs of same-bin or neighboring
    # readings. The strict upper triangle removes self-pairs and duplicates.
    rings = list(values)
    n = len(rings)
    alive = [(1<<n)-(2<<i) for i in range(n)]
    for t,d in enumerate(den):
        if not threshold:
            keys = [v[t] for v in values.values()]
        else:
            width = threshold*d
            u,w = width.numerator,width.denominator
            keys = [v[t]*w//u for v in values.values()]
        bins = defaultdict(int)
        for i,k in enumerate(keys):
            bins[k] |= 1<<i
        for i,k in enumerate(keys):
            allowed = bins[k]
            if threshold:
                allowed |= bins.get(k-1,0)|bins.get(k+1,0)
            alive[i] &= allowed
    for i,z in enumerate(alive):
        while z:
            bit = z&-z
            yield rings[i],rings[bit.bit_length()-1]
            z -= bit


def rounded(values,den,base,digits):
    if digits is None:
        return None
    for k in range(digits+1):
        scale = base**k
        codes = set()
        for seq in values.values():
            code = tuple((2*scale*t//d+1)//2 for t,d in zip(seq,den,strict=True))
            if code in codes:
                break
            codes.add(code)
        else:
            return k
    raise AssertionError("Insufficient grid precision")


def check(row,name,p,q,rings,records):
    values = {}
    for x,seq,den in history(rings,p,q):
        values[x] = seq
    def delta(x,y):
        return [Fraction(u-v,d) for u,v,d in zip(values[x],values[y],den,strict=True)]
    def W(t):
        return sum(Fraction(p,q)**a for a in range(t))
    r = Fraction(p,q)
    G = 6*r**25*(1-r)/(27*W(18)**3)
    assert delta(*LONG)==[0]*17+[G]
    assert delta(*SEVEN)[:7]==[0]*6+[6*r**8/(27*W(7)**3)]
    cutoff = G
    bracket = None
    if name=="near_peak":
        upper = Fraction(p+1,q)
        def derivative(z):
            return (25/z-4/(1-z)+54*z**17/(1-z**18))
        assert derivative(r)>0>derivative(upper)
        # Twice the maximum change of a pair distance over the bracket.
        cutoff += 204*(upper-r)/r
        bracket = 1
    best = []
    distance = None
    for x,y in contenders(values,den,cutoff):
        gap = max(map(abs,delta(x,y)))
        if bracket and (x,y)!=tuple(sorted(LONG)) and gap<=cutoff:
            bracket = 0
        if distance is None or gap<distance:
            distance,best = gap,[]
        if gap==distance:
            best.append((x,y))
    assert distance is not None and distance<=G
    pair = min(best)
    final = sorted(v[-1] for v in values.values())
    last = Fraction(min(b-a for a,b in pairwise(final)),den[-1])
    expected = [name,p,q,10966,60121095,distance.numerator,distance.denominator,
                len(best),*pair,last.numerator,last.denominator]
    for base in (10,2):
        safe = None
        if distance:
            safe = 0
            size = Fraction(1)
            while size>=distance:
                size /= base
                safe += 1
            assert size<distance<=size*base
        expected.extend([safe,rounded(values,den,base,safe)])
    expected.append(bracket)
    fields = ("case p q classes pairs gap_num gap_den closest_pairs X Y last_num "
              "last_den decimal_safe decimal_grid binary_safe binary_grid bracket")
    assert list(row)==fields.split()
    for key,v in zip(row,expected,strict=True):
        assert row[key]==("" if v is None else str(v)),(name,key,row[key],v)
    for role,(x,y) in (("closest",pair),("long",LONG),("seven",SEVEN)):
        for t,value in enumerate(delta(x,y),1):
            entry = next(records)
            assert list(entry)=="case role X Y tick signed_num signed_den".split()
            fields = name,role,x,y,t,value.numerator,value.denominator
            assert list(entry.values())==list(map(str,fields))
    return (float(distance),len(best),*pair,*expected[12:])


def verify(details):
    rings = masks()
    records = read("witnesses.csv")
    for row,(name,p,q) in zip(read("cases.csv"),TESTS,strict=True):
        data = check(row,name,p,q,rings,records)
        if details:
            print("135",name,*data)
    assert next(records,None) is None
    print("135 verified seven retentions on 10,966 rings and 378 witness entries.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable verification.")
    verify("--details" in sys.argv)
