"""Try every next token in every feasible prefix and compare a direct order oracle."""
from itertools import combinations, product
from reference_order import monitor


def check(code):
    sums=set()
    for x in code:
        for h in product(*(range(t+1) for t in x)):
            if h!=x:
                sums.add(h)
    bad=any(c in sums for c in code)
    try:
        start,rules=monitor(code)
    except ValueError:
        assert bad
        return 0
    assert not bad and set(rules)==sums
    assert (start=="flag")==((0,0) in code)
    for z in code:
        for p in product(*(range(t+1) for t in z)):
            for j in range(2):
                if p[j]<z[j]:
                    q=tuple(n+(i==j) for i,n in enumerate(p))
                    assert rules[p][j]==("flag" if q==z else q)
    return 1


if __name__=="__main__":
    alphabet=list(product(range(3),repeat=2))
    print("valid families",sum(check(c) for k in range(1,10) for c in combinations(alphabet,k)))
