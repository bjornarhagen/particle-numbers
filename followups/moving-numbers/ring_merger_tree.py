"""First heading-memory term for an arbitrary light table and a known launch word."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache


@lru_cache(None)
def histories(m):
    # Each cluster is the bit mask of its original particles.
    def paths(stages,joins):
        live = stages[-1]
        if len(live) == 2:
            terms = []
            for a,stage in enumerate(stages):
                for x in stage:
                    z,path = x,()
                    for b in range(a+1,len(stages)):
                        left,right = joins[b-1]
                        if z in (left,right):
                            path += (2*(b-1)+int(z==right),)
                            z = left|right
                        if not path:
                            continue
                        count = sum(sum(bool(v & x) for v in s)*sum(not v & z for v in s)
                                    for s in stages[:a+1])
                        terms.append((path,count))
            yield joins,tuple(terms)
            return
        for left,right in combinations(live,2):
            nxt = tuple(v for v in live if v not in (left,right))+(left|right,)
            yield from paths(stages+(nxt,),joins+((left,right),))
    return tuple(paths((tuple(1<<j for j in range(m)),),()))


def signal(word,f,g,q,p):
    """T from II, AA, mixed probabilities of A and match retention p."""
    assert len(word)>=2 and set(word)<=set("IA")
    f,g,q,p = map(F,(f,g,q,p))
    assert all(0<=x<=1 for x in (f,g,q,p))
    labels = {1<<j:int(v=="A") for j,v in enumerate(word)}
    def run(j,prob,edges):
        if j == len(joins):
            total = 0
            for path,count in terms:
                product = count
                for h in path:
                    product *= edges[h]
                total += product
            return prob*total
        a,b = joins[j]
        x,y = labels[a],labels[b]
        chance = (f,q,g)[x+y]
        subtotal = 0
        for w,pw in enumerate((1-chance,chance)):
            if pw:
                labels[a|b] = w
                rate = p/(1+(x==y))
                keep = (rate*(w==x),rate*(w==y))
                subtotal += run(j+1,prob*pw,edges+keep)
        return subtotal
    total = 0
    for joins,terms in histories(len(word)):
        total += run(0,F(1),())
    return total/2


def direct(n,word,law,r,sites=None,alpha=1,kappa=1,left=1):
    """Literal derivative of a specified survivor count probability, lazy first headings."""
    from itertools import product
    from math import lcm
    f,g,q,p = map(F,law)
    scale = 2*p.denominator*lcm(f.denominator,g.denominator,q.denominator)
    assert all(0<=x<=1 for x in (f,g,q,p))
    @lru_cache(None)
    def outcomes(x,y,d,e):
        b = (f,q,g)[x+y]
        result = {}
        for w,pw in enumerate((1-b,b)):
            if not pw:
                continue
            parents = [u for z,u in ((x,d),(y,e)) if w==z]
            choices = [(0,1-p if parents else 1)]
            if parents:
                choices.extend((u,p/len(parents)) for u in parents)
            for u,pu in choices:
                v = scale*pw*pu
                assert v.denominator == 1
                if v:
                    result[w,u] = result.get((w,u),0)+int(v)
        assert sum(result.values()) == scale
        return tuple(result.items())

    @lru_cache(None)
    def gen(s,j):
        if j==0 or len(s)<left or j<len(s)-left or (left==1 and len(s)==1):
            return int(len(s)==left and j==0)
        total = 0
        here = gen(s,j-1)
        for i,(x,a,d) in enumerate(s):
            if j>len(s)-left:
                for u in ((d,) if d else (-1,1)):
                    t = s[:i]+s[i+1:]+((x,(a+u)%n,u),)
                    rate = alpha*(scale if d else scale//2)
                    total += rate*(gen(tuple(sorted(t)),j-1)-here)
            for h,(y,b,e) in enumerate(s[:i]):
                if a!=b:
                    continue
                rest = s[:h]+s[h+1:i]+s[i+1:]
                for (w,u),v in outcomes(x,y,d,e):
                    t = tuple(sorted(rest+((w,a,u),)))
                    total += kappa*v*(gen(t,j-1)-here)
        return total
    if sites is None:
        starts = ((0,)+s for s in product(range(n),repeat=len(word)-1))
        count = n**(len(word)-1)
    else:
        assert len(sites)==len(word)
        starts,count = [sites],1
    total = sum(gen(tuple(sorted((int(x=="A"),a,0) for x,a in zip(word,s))),r) for s in starts)
    gen.cache_clear()
    return F(total,scale**r*count)


if __name__ == "__main__":
    # I is the identity and AA gives I in the original light table.
    for m in (3,4,5):
        print("lights, ranked histories",m,len(histories(m)))
        for k in range(m+1):
            w = "I"*(m-k)+"A"*k
            assert signal(w,0,0,1,0)==0
            print(w,signal(w,0,0,1,1))
