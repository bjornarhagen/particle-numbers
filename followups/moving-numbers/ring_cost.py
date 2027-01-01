"""Check every required offset tuple under common seed schedules."""
from collections import Counter
from itertools import product


def plan(g):
    n=2**g
    return [tuple(2 if (k>>j)&1==0 else 0 for k in range(n)) for j in range(g)]


def law(rows):
    n=len(rows[0])
    result=Counter()
    for offsets in product(range(n),repeat=len(rows)):
        counts=0
        for r in range(n):
            total=1
            for m,k in zip(rows,offsets):
                total*=m[(k-r)%n]
                if total==0:
                    break
            counts+=total
        result[counts]+=1
    return result


if __name__=="__main__":
    for g in range(1,5):
        n=2**g
        hist=law(plan(g))
        assert hist=={n:n**g}
        print("gates, sites, offset tuples",g,n,n**g)
    print("same profile",sorted(law(plan(3)[:1]*3).items()))
