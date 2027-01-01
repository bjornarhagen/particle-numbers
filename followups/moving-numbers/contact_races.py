"""Compute terminal probabilities by racing the actual events, including CC."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from contact_errors import success, false_match
from contact_reduction import end
from blind_comparison import C


def test(alpha,beta,gamma):
    @lru_cache(None)
    def outcomes(a,b,c):
        races=[]
        if a*b:
            races.extend([(alpha*a*b,(a-1,b-1,c+1)),(beta*a*b,(a-1,b,c))])
        if c>=2:
            races.append((gamma*c*(c-1)//2,(a+1,b+1,c-2)))
        if not races:
            return {(0,a,b,c):Q(1)}
        total=sum(r for r,y in races)
        result={}
        for r,y in races:
            for z,w in outcomes(*y).items():
                result[z]=result.get(z,0)+w*Q(r,total)
        return result
    p=Q(alpha,alpha+beta)
    checks=0
    for a,b,c in product(range(7),repeat=3):
        if not (min(a,b) or c):
            continue
        s=(0,a,b,c)
        dist=outcomes(a,b,c)
        assert sum(dist.values())==1 and dist[end(s)]==success(s,p)
        if a!=b:
            assert dist.get(C,0)==false_match(s,p)
        checks+=1
    return checks


if __name__=="__main__":
    print("exact rate cases",sum(test(*r) for r in ((1,1,1),(2,3,4),(7,1,11))))
