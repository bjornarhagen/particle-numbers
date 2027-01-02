"""Explore each possible contact, with free removal and retirement of I."""
from functools import lru_cache
from itertools import product
from blind_comparison import BINARY
from source_generation import phi


@lru_cache(None)
def best(x):
    result=0
    if x[0]:
        result=1+best((x[0]-1,)+x[1:])
    for i,n in enumerate(x):
        for j,m in enumerate(x):
            if n and m>(i==j):
                y=tuple(x[k]-(k==i)-(k==j)+BINARY[i][j][k] for k in range(4))
                result=max(result,best(y))
    return result


if __name__=="__main__":
    tight=cases=0
    for x in product(range(9),repeat=4):
        if sum(x)<=8:
            assert best(x)<=phi(x)//2
            tight+=best(x)==phi(x)//2
            cases+=1
    for m in range(19):
        assert best((0,m,0,0))==m//2
    print("cases and tight bounds",cases,tight)
