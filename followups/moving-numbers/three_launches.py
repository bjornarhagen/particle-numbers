"""Direct check that pairwise independence misses a three-gate bias."""
from itertools import product
from collections import Counter
from reused_phase import gate


if __name__=="__main__":
    seeds=[(r,s,(r+s)%2) for r,s in product(range(2),repeat=2)]
    for i,j in ((0,1),(0,2),(1,2)):
        assert len({(q[i],q[j]) for q in seeds})==4
    totals=Counter()
    for sites in product(((1,0),(0,1)),repeat=4):
        mass=0
        for seed in seeds:
            x=sites[0]
            for r,y in zip(seed,sites[1:]):
                x=gate(x,y,(2,0),r)
            mass+=sum(x)
        assert mass%4==0
        totals[mass//4]+=1
    assert totals=={0:8,2:8}
    print("mean totals on 16 pulse fields",sorted(totals.items()))
