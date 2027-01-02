"""Try every labeled merge tree of the residual groups, without a denomination set."""
from itertools import combinations


def trees(forest,d,used):
    if len(forest)==1:
        return 1
    count=0
    for i,j in combinations(range(len(forest)),2):
        a,b=forest[i],forest[j]
        if a==b==d:
            continue
        z=a+b
        assert z not in used and z%d
        rest=forest[:i]+forest[i+1:j]+forest[j+1:]+(z,)
        count+=trees(rest,d,used|{z})
    return count


if __name__=="__main__":
    forests=paths=0
    for T in range(2,40):
        for j in range(1,T.bit_length()):
            d=2**j
            smaller=tuple(1<<k for k in range(j) if T>>k&1)
            start=(d,)*(T//d)+smaller
            if len(start)>7:
                continue
            n=trees(start,d,{1<<k for k in range(j+1)})
            assert bool(n)==bool(smaller or len(start)==1)
            paths+=n
            forests+=1
    print("residual forests and full merge orders",forests,paths)
