"""Shortest histories on consecutive occupied sites, with one output per contact."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product


def point(n,x):
    return tuple(int(x==i) for i in range(n))


def donor(t,p,x,y):
    return F(p*t[x][y][x],1+(x==y))


def averages(t,p,x,y,z):
    return tuple(sum(w*donor(t,p,*pair(u)) for u,w in enumerate(t[x][y]))
                 for pair in (lambda u:(u,z),lambda u:(z,u)))


def shortest(t,p):
    # Delay drawing each heading until the first time it moves.
    @lru_cache(None)
    def calc(s):
        if len(s)==1:
            return F(1)
        total = 0
        lo,hi = s[0][0],s[-1][0]
        if lo<hi:
            for i,d in ((0,1),(len(s)-1,-1)):
                a,x,h = s[i]
                if a==s[i+d][0] or h==-d:
                    continue
                u = tuple(sorted(s[:i]+s[i+1:]+((a+d,x,d),)))
                total += calc(u)/(1+(h==0))
        for i,j in combinations(range(len(s)),2):
            a,x,h = s[i]
            b,y,k = s[j]
            if a!=b:
                continue
            rest = s[:i]+s[i+1:j]+s[j+1:]
            for z,v in enumerate(t[x][y]):
                if not v:
                    continue
                cand = [d for label,d in ((x,h),(y,k)) if label==z]
                keep = F(p) if cand else F(0)
                for d in set([0]+cand):
                    w = (1-keep)*(d==0)+keep*cand.count(d)/max(1,len(cand))
                    if w:
                        total += v*w*calc(tuple(sorted(rest+((a,z,d),))))
        return total
    def evaluate(*stacks):
        assert all(stacks)
        return calc(tuple(sorted((j,x,0) for j,xs in enumerate(stacks) for x in xs)))
    evaluate.clear = calc.cache_clear
    return evaluate


def example():
    # A three-label unital, nonassociative table.
    u,a,b = (point(3,i) for i in range(3))
    w = lambda i,j,k:tuple(F(x,6) for x in (i,j,k))
    return ((u,a,b),(a,w(1,2,3),w(2,3,1)),(b,w(2,3,1),w(3,2,1)))


if __name__ == "__main__":
    t,p = example(),F(1,3)
    read = shortest(t,p)
    for x,y,z in product(range(3),repeat=3):
        m,n = averages(t,p,x,y,z)
        assert 4*read((x,),(y,),(x,)) == 10+2*donor(t,p,x,y)
        for q in range(3):
            assert 4*read((x,y),(z,),(q,)) == 20+6*donor(t,p,q,z)+m
        assert 4*read((z,),(x,y),(z,)) == 76+4*donor(t,p,z,x)*donor(t,p,z,y)+4*n
    print("all donor and averaged donor identities, three labels, retention 1/3")
