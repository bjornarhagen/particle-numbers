"""How many calibration records have the wrong answer somewhere in their class?"""
from collections import defaultdict
from itertools import product
from blind_tables import table, mixing
from drop_associativity import positive


def pooled(T):
    left=tuple(tuple(map(sum,zip(*row))) for row in zip(*T))
    right=tuple(tuple(map(sum,zip(*row))) for row in T)
    return left,right


def groups():
    result=defaultdict(list)
    for z in product(list(product(range(2),repeat=3)),repeat=4):
        T=table(z)
        if mixing(T):
            result[pooled(T)].append((positive(T),z))
    return result


if __name__=="__main__":
    entries=groups()
    mixed=[v for v in entries.values() if len(set(valid for valid,_ in v))==2]
    print("records, ambiguous records, valid tables in them",len(entries),len(mixed),
          sum(valid for v in mixed for valid,_ in v))
    assert (len(entries),len(mixed),sum(ok for v in mixed for ok,_ in v))==(486,10,11)
