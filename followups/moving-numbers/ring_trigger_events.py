"""Small seeded event simulations. No large-packet approximation or timing cuts."""
from itertools import combinations
from random import Random
from blind_comparison import BINARY


def fire(bits,n,k,tick,rng):
    s=[(x,n//4) for x in bits]+[(2,0),(2,n//2)]
    t=0.0
    while True:
        meet=[(j,i) for j,i in combinations(range(len(s)),2) if s[j][1]==s[i][1]]
        total=len(s)+len(meet)*k
        t+=rng.expovariate(total)
        if t>tick:
            return 0
        j=rng.randrange(total)
        if j<len(s):
            x,p=s[j]
            d=rng.choice((-1,1)) if x<2 else (1 if x==2 else -1)
            s[j]=(x,(p+d)%n)
        else:
            i,j=meet[(j-len(s))//k]
            y,p=s.pop(j)
            x,u=s.pop(i)
            assert u==p
            out=BINARY[x][y] if rng.randrange(2) else BINARY[y][x]
            s.extend((z,p) for z,v in enumerate(out) for _ in range(v))
            if sum(1+(z>=2) for z,p in s)<4:
                return 1


rng=Random(433)
for bits in ((0,0),(0,1),(1,0),(1,1)):
    hits=sum(fire(bits,256,10**6,387,rng) for _ in range(256))
    print("two-light setting",bits,hits,"of 256")
    assert (80<=hits<=176) if sum(bits)==1 else hits<=2
