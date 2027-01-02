"""Local prediction in a Boolean square lattice gas, using exact transition laws."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def macro(bits):
    return (sum(bits),)+tuple(bits[i]-bits[i+1] for i in range(0,len(bits),2))


def states(d):
    return list(product((0,1),repeat=2*d))


def square(bits,turn):
    if macro(bits)!=(2,0,0):
        return {bits:F(1)}
    swapped = bits[2:]+bits[:2]
    return {out:p for out,p in ((bits,1-turn),(swapped,turn)) if p}


def signature(law):
    return tuple(sorted(law.items()))


if __name__=="__main__":
    for turn in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
        classes = defaultdict(set)
        for s in states(2):
            law = square(s,turn)
            assert sum(law.values())==1 and all(macro(t)==macro(s) for t in law)
            classes[macro(s)].add(signature(law))
        count = len(set.union(*classes.values()))
        assert len(classes)==15 and count==16-(turn==F(1,2))
        print("turn, macrostates, distinct laws",turn,len(classes),count)
