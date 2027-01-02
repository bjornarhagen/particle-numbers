"""Leader-free, positive threshold flags by merging a unary input."""
from itertools import combinations


def binary_set(T):
    k=T.bit_length()-1
    parts={1<<j for j in range(k+1)}
    prefix=1<<k
    for j in reversed(range(k)):
        if T>>j&1:
            prefix+=1<<j
            parts.add(prefix)
    return tuple(sorted(parts))


def size_bound(T):
    return 1+(T-1).bit_length()


def successors(bank,coins):
    for i,j in combinations(range(len(bank)),2):
        z=bank[i]+bank[j]
        if z in coins:
            yield tuple(sorted(bank[:i]+bank[i+1:j]+bank[j+1:]+(z,)))


if __name__=="__main__":
    for T in range(1,10001):
        coins=binary_set(T)
        assert len(coins)==T.bit_length()-1+bin(T).count("1")
        assert len(coins)>=size_bound(T) and coins[-1]==T
        if not T&(T-1):
            assert len(coins)==size_bound(T)
    for T in (1,2,3,4,6,7,12,15,16,31,32,33,64):
        print("target, lower bound, types",T,size_bound(T),binary_set(T))
