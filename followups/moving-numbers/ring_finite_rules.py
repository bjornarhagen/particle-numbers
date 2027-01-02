"""A finite test of directed donor response, with rational Poisson enclosures."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,product,permutations
from math import factorial
from ring_five_rules import rules
from ring_placed_rules import rates


def finite(force,n=6,sites=(0,1,2),t=2,depth=48):
    # Rates one, uniformized at six. Integer transition weights sum to 12.
    dist = {tuple(zip(sites,s)):1 for s in product((-1,1),repeat=3)}
    num = den = 0
    assert 6*t<depth+2
    for j in range(depth+1):
        assert sum(dist.values()) == 8*12**j
        num += F(dist.get((),0),8*factorial(j))*F(t,2)**j
        den += F((6*t)**j,factorial(j))
        nxt = defaultdict(int)
        for state,w in dist.items():
            idle = 12
            for k,(a,d) in enumerate(state):
                nxt[state[:k]+(((a+d)%n,d),)+state[k+1:]] += 2*w
                idle -= 2
            for a,b in combinations(range(len(state)),2):
                pos = state[a][0]
                if pos != state[b][0]:
                    continue
                idle -= 2
                if len(state)==2:
                    nxt[()] += 2*w
                elif force in ((a,b),(b,a)):
                    nxt[(state[3-a-b],state[force[0]])] += 2*w
                else:
                    for h in (-1,1):
                        nxt[(state[3-a-b],(pos,h))] += w
            nxt[state] += idle*w
        dist = nxt
    tail = F((6*t)**(depth+1),factorial(depth+1))/(1-F(6*t,depth+2))
    return num/(den+tail),(num+tail)/den


R,S,V = map(F,(".002010175393","-.000996769340","-.000346907312"))


def matrix(r,s,v):
    return ((2*v,0,2*r,2*s),(0,2*v,2*s,2*r),
            (r+s,0,s+v,r+v),(0,r+s,r+v,s+v))


def determinant(M):
    val = 0
    for perm in permutations(range(len(M))):
        term = 1
        for i,j in enumerate(perm):
            term *= M[i][j]*(-1)**sum(h>j for h in perm[:i])
        val += term
    return val


def projections(r,s,v):
    for name,law in rules():
        vals = rates(law+(1,))
        yield tuple(sum(x*y for x,y in zip(matrix(r,s,v)[j],vals)) for j in (0,3))


if __name__ == "__main__":
    l,h = finite(None)
    assert h-l < F(1,10**14)
    for (i,j),v in zip(((0,1),(1,0),(0,2)),(R,S,V)):
        x,y = finite((i,j))
        assert v-F(1,10**12) < x-h <= y-l < v+F(1,10**12)
        print("donor, partner, response",i,j,float(x-h),float(y-l))
    m = matrix(R,S,V)
    d = determinant(m)
    assert abs(d)==4*(R-S)*(R+S-2*V)*(R+S+V)**2
    assert min(R-S,R+S-2*V,R+S+V)>F(".0006")
    rays = list(projections(R,S,V))
    margin = min(abs(determinant(pair)) for pair in combinations(rays,2))
    assert margin>F("3.29e-8") and max(abs(x) for pair in rays for x in pair)<F(".01")
    print("baseline, determinant and minimum ray area",float(l),float(d),float(margin))
