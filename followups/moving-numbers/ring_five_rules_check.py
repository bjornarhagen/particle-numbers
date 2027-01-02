"""Literal order-seven generator and potential donor distributions."""
from fractions import Fraction as F
from collections import Counter
from itertools import product, permutations
from ring_merger_tree import direct, signal
from ring_five_rules import rules


def donors(k,priority,disjoint):
    result = Counter()
    for a,b,c,d in permutations((1,)*k+(0,)*(4-k)):
        for u,v in product(range(2),repeat=2):
            first = u if a==b else int(b==priority)
            x,y = (c,d) if disjoint else ((a,b)[first],c)
            second = v if x==y else int(y==priority)
            result[first,second] += 1
    return result


if __name__ == "__main__":
    for k in range(5):
        for disjoint in (True,False):
            assert donors(k,0,disjoint) == donors(k,1,disjoint)
    fresh = 81*direct(3,"IIIAA",(0,0,0,0),7)
    assert fresh == -1171680
    for bits,law in rules():
        v = 81*direct(3,"IIIAA",law+(1,),7)
        assert v-fresh == signal("IIIAA",*law,1)
    print("checked both possible second contacts and all twelve seventh derivatives")
