"""Forward finite check on all mixtures of up to five participants."""
from itertools import product
from functools import lru_cache
from same_weight_flag import rules, below, basis, minima


def test(enabled):
    @lru_cache(None)
    def reachable(x):
        flags={j for j,n in enumerate(x) if n}
        for need,give in enabled:
            if below(need,x):
                flags.update(reachable(tuple(n-a+b for n,a,b in zip(x,need,give))))
        return flags

    sets=[minima(b,enabled) for b in basis]
    tests=0
    for x in product(range(6),repeat=4):
        if sum(x)<=5:
            assert reachable(x)=={j for j,U in enumerate(sets) if any(below(y,x) for y in U)}
            tests+=1
    return tests


if __name__=="__main__":
    print("forward comparisons",sum(test([r for b,r in zip(mask,rules) if b])
                                    for mask in product(range(2),repeat=len(rules))))
