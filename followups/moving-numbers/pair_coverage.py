"""All relative contact multisets with n contacts in n sites."""
from itertools import combinations_with_replacement
from collections import Counter


def profiles(n):
    for values in combinations_with_replacement(range(n),n):
        yield tuple(values.count(k) for k in range(n))


def readers(m):
    n=len(m)
    return {tuple(m[(j-i)%n] for j in range(n)) for i in range(n)
            if all(not m[k] or m[(k+j)%n]==m[j] for j in range(n) for k in range(n))}


if __name__=="__main__":
    for n in range(2,10):
        found=Counter(len(readers(m)) for m in profiles(n))
        assert found[1]==1
        assert sum(found.values())-found[0]==sum(n%j==0 for j in range(1,n+1))
        print("sites, profiles, distribution",n,sum(found.values()),sorted(found.items()))
