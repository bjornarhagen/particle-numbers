"""Alternate order of enumeration and separate forward probability calculation."""
from itertools import product
from collections import defaultdict, Counter
from fractions import Fraction as F
from one_view import weight
from unforced_weight import transitions
from change_stock import mass
from fresh_splits import cases, group, affinity, add


def forward(x,q):
    pending={x:F(1)}
    out=[F(0)]*(weight(x)+1)
    while pending:
        step=defaultdict(F)
        for y,prob in pending.items():
            moves=list(transitions(y))
            denominator=q+sum(r for _,r in moves)
            out[weight(y)]+=q*prob/denominator
            for z,r in moves:
                step[z]+=r*prob/denominator
        pending=step
    assert tuple(out)==mass(x,q)


if __name__=="__main__":
    seen=Counter()
    ratios=[]
    for w in (11,12):
        expected={(i,a,b,c) for i,a,b,c in product(range(w+1),repeat=4)
                  if i+a+2*(b+c)==w and a>0 and b>=c}
        assert expected=={x for x,y in cases(w)}
        for x,y in cases(w):
            if seen[group(x)]==0:
                for z in (x,y,add(x,1),add(y,1)):
                    forward(z,2)
            seen[group(x)]+=1
            raw,raw_hi=affinity(mass(x,2),mass(y,2))
            one,one_hi=affinity(mass(add(x,1),2),mass(add(y,1),2))
            assert (raw==1)==(sum(x[2:])<2)
            if raw<1:
                ratios.append(((1-raw_hi)/(1-one),x))
    print("minimum lower bound for raw / added affinity deficit",float(min(ratios)[0]),min(ratios)[1])
    print("recorded groups",sorted(seen.items()))
