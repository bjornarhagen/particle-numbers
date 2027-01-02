"""One cubic grid, two completions for multiple arrivals."""
from collections import defaultdict
from fractions import Fraction as F
from ring_lattice_state import signature, macro, states


def laws(d,full):
    groups = defaultdict(list)
    for s in states(d):
        groups[macro(s)].append(s)
    for label,inputs in groups.items():
        for i in inputs:
            outputs = inputs if full or sum(i)==2 else [i]
            yield i,label,{x:F(1,len(outputs)) for x in outputs}


if __name__=="__main__":
    for d in range(1,6):
        for full in (False,True):
            rows = list(laws(d,full))
            assert len(rows)==4**d
            expected = 3**d+d*3**(d-1) if full else 4**d-d+1
            assert len({signature(law) for _,_,law in rows})==expected
            assert all(sum(law.values())==1 and all(macro(x)==label for x in law)
                       for _,label,law in rows)
            print("axes, redistribute all, distinct outgoing laws",d,full,expected)
