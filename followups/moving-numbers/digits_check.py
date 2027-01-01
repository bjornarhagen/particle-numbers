"""Finite normal-form test without assuming a particular evaluation algorithm."""
from itertools import product

for q in range(2,6):
    carry={}
    for a in product(range(q+1),repeat=5):
        n=sum(c*(-q)**i for i,c in enumerate(a))
        raw=list(a)
        j=0
        while j<len(raw):
            digit=raw[j]%q
            transfer=(digit-raw[j])//q
            raw[j]=digit
            if transfer:
                if j+1==len(raw):raw.append(0)
                raw[j+1]+=transfer
            j+=1
        while len(raw)>1 and raw[-1]==0:raw.pop()
        assert n==sum(c*(-q)**i for i,c in enumerate(raw))
        assert carry.setdefault(n,raw)==raw
    print("base",-q,(q+1)**5,"redundant inputs",len(carry),"normal forms")
