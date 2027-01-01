"""Independent space-time predictions for coefficient records."""
from collections import Counter
from itertools import product

def replay(a,b):
    p=[j for j,x in enumerate(a) for _ in range(x)][::-1]
    q=[j for j,x in enumerate(b) for _ in range(x)]
    r=[-10-i+2*k for i,k in enumerate(p)]
    l=[10+j+2*k for j,k in enumerate(q)]
    h=Counter(r+l)
    old=Counter([i-1 for i in r]+[j+1 for j in l])
    target=Counter()
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            t=10+i+j-x+y
            target[t,x+y]+=1
            target[t+1,x+y]+=1
    sums=Counter()
    for t in range(40):
        active={k for k,v in h.items() if v}
        for k in range(-5,11):
            assert h[k]>=0 and h[k]-(k in active)==target[t,k]
            sums[k]+=int(k in active)
        assert all(not target[t,k] for k in range(5) if k not in h)
        y=Counter({k:2*h[k]-old[k] for k in set(old)|set(h)})
        for k in active:
            y[k]-=2
            y[k-1]+=1
            y[k+1]+=1
        assert min(y.values(),default=0)>=0
        old,h=h,+y
    assert all(sums[k]==len(p)+len(q) for k in range(5))


words=list(product(range(3),repeat=3))
for a,b in product(words,repeat=2):
    replay(a,b)
print(len(words)**2,"degree two trace pairs, every contact tick and both populations")
