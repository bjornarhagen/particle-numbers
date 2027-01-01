"""Common positive arithmetic by an integer subspace test, with labels tracked."""
from itertools import combinations
from collections import Counter
from blind_tables import table, law_list


def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def same(z,w):
    T=table(z)
    B=tuple(tuple(sum(T[i][j][k] for i in range(3)) for j in range(3)) for k in range(3))
    first=normal=None
    for x,y in zip(z,w):
        v=diff(x,y)
        for _ in range(3):
            if any(v):
                if min(v)>=0 or max(v)<=0:
                    return False
                if first is None:
                    first=v
                elif normal is None:
                    trial=cross(first,v)
                    if any(trial):
                        if min(trial)<=0<=max(trial):
                            return False
                        normal=trial
                elif dot(normal,v):
                    return False
            v=tuple(dot(row,v) for row in B)
    return True


def swap(z):
    return tuple((a,c,b) for a,b,c in z[::-1])


if __name__=="__main__":
    for q in (1,2):
        laws=list(law_list(q))
        pairs=list(combinations(laws,2))
        ties=[(z,w) for z,w in pairs if same(z,w)]
        assert all(same(w,z) for z,w in ties)
        counts=Counter(sum(same(z,w) for w in laws) for z in laws)
        sizes={k:v//k for k,v in sorted(counts.items())}
        print("cap, survivors, pairs, tied",q,len(laws),len(pairs),len(ties))
        print("classes by size",sizes)
        print("exchanges, tied exchanges, other ties",sum(swap(z)==w for z,w in pairs),
              sum(swap(z)==w for z,w in ties),sum(swap(z)!=w for z,w in ties))
        print("distinct weight vectors",sum(sizes.values()))
