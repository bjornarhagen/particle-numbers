"""An exact positive-character test for mixing tables without assuming associativity."""
from itertools import product
from collections import Counter
from blind_tables import table, mixing, associative
from table_changes import diff, dot, cross


def multiply(x,y):
    a,b,c=x
    return tuple(a*j+b*k+c*l for j,k,l in zip(*y))


def positive(T):
    # Rows of M contain outputs L e_j, with the equal bath multiplying on the left.
    M=tuple(tuple(map(sum,zip(*row))) for row in zip(*T))
    pivot=normal=None
    for y in (1,2):
        R=tuple(row[y] for row in T)
        for j in (1,2):
            v=diff(multiply(M[j],R),multiply(R[j],M))
            for _ in range(3):
                if not any(v):
                    break
                if min(v)>=0 or max(v)<=0:
                    return False
                if pivot is None:
                    pivot=v
                elif normal is None:
                    t=cross(pivot,v)
                    if any(t):
                        if min(t)<=0<=max(t):
                            return False
                        normal=t
                elif dot(normal,v):
                    return False
                v=multiply(v,M)
    return True


def readings(cap):
    for z in product(list(product(range(cap+1),repeat=3)),repeat=4):
        T=table(z)
        if mixing(T):
            yield z,positive(T)


if __name__=="__main__":
    for cap in (1,2):
        kept=[]
        n=0
        for z,ok in readings(cap):
            n+=1
            if ok:
                kept.append(z)
        counts=Counter((associative(table(z)),z[1]==z[2]) for z in kept)
        assert (n,len(kept))=={1:(700,18),2:(243936,439)}[cap]
        print("cap, mixed, exact positive",cap,n,len(kept))
        print("associative, commutative and numbers",sorted(counts.items()))
        print("one output",sum(all(sum(v)==1 for v in z) for z in kept))
