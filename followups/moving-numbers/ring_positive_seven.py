"""Enumerate the sign and determinant checks in the seven-name proof."""
from itertools import combinations, permutations, product


if __name__ == "__main__":
    count = 0
    for x in product((-1,0,1),repeat=5):
        if not any(x):
            continue
        assert any(min(triple)>=0 and max(triple)>0 or max(triple)<=0 and min(triple)<0
                   for triple in combinations(x,3))
        count += 1
    assert count==242
    terms = []
    for p in permutations(range(3)):
        if all(i!=j for i,j in enumerate(p)):
            inversions = sum(p[i]>p[j] for i,j in combinations(range(3),2))
            terms.append((-1)**inversions)
    assert terms==[1,1]
    for positive in combinations(range(4),2):
        signs = tuple(1 if i in positive else -1 for i in range(4))
        for extra in (-1,0,1):
            assert any(all(x>=0 for x in (*pair,extra)) or all(x<=0 for x in (*pair,extra))
                       for pair in combinations(signs,2))
    print("weak-sign patterns",count,"determinant signs",terms,"last sign checks",6*3)
