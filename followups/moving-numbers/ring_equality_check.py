"""Enumerate raw outcome pairs. Verify equality grouping without using labels in the decision."""
from itertools import permutations,product
from fractions import Fraction as F
from ring_hidden_family import family
from ring_equality import same


def grouped(values):
    reps,counts = [],[0]*5
    for v in values:
        j = next((i for i,z in enumerate(reps) if z==v),len(reps))
        if j==len(reps):
            reps.append(v)
        counts[j] += 1
    return sorted(counts)[2]


if __name__ == "__main__":
    for s in (0,1):
        r = family(s)[3][4]
        assert same(r) == sum(r[i]*r[j] for i,j in product(range(5),repeat=2) if i==j)
        for perm in permutations(range(5)):
            sample = [perm[i] for i in range(5) for _ in range(int(r[i]*240))]
            assert (grouped(sample)>=48)==bool(s)
        assert sorted(r)==sorted(family(-s)[3][4])
    assert grouped([1,1,2])==0
    print("equality enumerated, 240 relabellings and zero padding checked")
