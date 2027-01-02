"""Count unlabeled shortest paths independently, without the endpoint shortcut."""
from collections import Counter
from itertools import combinations
from fractions import Fraction as F
from ring_four_signatures import donor, averages, shortest, example


def paths(s,hops):
    if len(s)==1:
        return Counter({s[0]:int(hops==0)})
    c = Counter()
    if hops:
        for i,a in enumerate(s):
            for u in (-1,1):
                c.update(paths(s[:i]+((a+u)%5,)+s[i+1:],hops-1))
    for i,j in combinations(range(len(s)),2):
        if s[i]==s[j]:
            c.update(paths(s[:i]+s[i+1:],hops))
    return c


if __name__ == "__main__":
    assert paths((0,0,1,2),2)==Counter({0:6,1:13,2:1})
    assert paths((0,1,1,2),2)==Counter({0:4,1:68,2:4})
    t = example()
    for p in (F(1),F(2,5)):
        read = shortest(t,p)
        for x,y,z in ((1,1,2),(1,2,0),(2,2,1)):
            m,n = averages(t,p,x,y,z)
            # Recover the two donor averages from separate placements.
            assert 4*read((x,y),(z,),(0,))-20-6*donor(t,p,0,z) == m
            assert read((z,),(x,y),(z,))-19-donor(t,p,z,x)*donor(t,p,z,y) == n
            assert 2*(1-averages(t,p,x,y,0)[0]/p)==t[x][y][0]
    print("shortest path counts and unit-return calibration passed")
