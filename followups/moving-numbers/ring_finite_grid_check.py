"""Check the annihilator against labelled absolute path derivatives, with doubled rates."""
from collections import Counter
from itertools import product,combinations
from ring_finite_grid import common


def derivatives(rule,count):
    d = Counter(tuple((x,i,v) for i,(x,v) in enumerate(zip((0,1,0),s)))
                for s in product((-1,1),repeat=3))
    for _ in range(count):
        yield d.get((),0)
        nxt = Counter()
        for state,val in d.items():
            for i,(x,a,h) in enumerate(state):
                t = state[:i]+((x,(a+h)%4,h),)+state[i+1:]
                nxt[t] += 2*val
                nxt[state] -= 2*val
            for i,j in combinations(range(len(state)),2):
                x,a,h = state[i]
                y,b,k = state[j]
                if a!=b:
                    continue
                nxt[state] -= 2*val
                if len(state)==2:
                    nxt[()] += 2*val
                    continue
                z = rule(x,y)
                signs = [d for w,d in ((x,h),(y,k)) if z==w] or [-1,1]
                for u in signs:
                    nxt[(state[3-i-j],(z,a,u))] += (2//len(signs))*val
        d = {k:v for k,v in nxt.items() if v}


if __name__ == "__main__":
    p = common(4,3)
    starts = []
    for law in (min,max,lambda x,y:x^y):
        d = list(derivatives(law,len(p)+5))
        starts.append(d[4])
        for i in range(6):
            assert sum(c*2**j*d[i+len(p)-1-j] for j,c in enumerate(p))==0
    assert len(set(starts))>1
    print("18 recurrence tests on three labelled laws",starts)
