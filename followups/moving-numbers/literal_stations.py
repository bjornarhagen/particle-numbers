"""Randomized literal collisions with all I particles kept at their own addresses."""
from random import Random
from itertools import combinations_with_replacement
from stop_inside import setup, inverse
from blind_comparison import I, BINARY
from signal_cost import binary_set
from one_view import weight


def trial(x,M,rng):
    T=3*M
    places=binary_set(T)
    positions=(1,)*5+places[1:]
    bank=list(map(list,setup(x)))+[[3*(M-sum(x)),0,0,0]]+[[0]*4 for p in positions[5:]]
    options=[(i,j,positions.index(positions[i]+positions[j]))
             for i,j in combinations_with_replacement(range(len(bank)),2)
             if positions[i]+positions[j] in places]
    count=0
    while True:
        moves=[(2,k,k,k) for k in (2,3) if bank[k][2]>=2]
        moves.extend((0,i,j,t) for i,j,t in options if bank[i][0] and bank[j][0]>(i==j))
        if not moves:
            break
        assert not bank[-1][0]
        h,i,j,t=rng.choice(moves)
        bank[i][h]-=1
        bank[j][h]-=1
        for k,v in enumerate(BINARY[h][h]):
            bank[t][k]+=v
        count+=1
    assert bank[-1]==list(I) and not any(row[0] for row in bank[:-1])
    assert inverse(tuple(map(weight,bank[:4])))==x
    assert count==3*M-1+sum(t[2]//2 for t in setup(x)[2:])
    return count


if __name__=="__main__":
    rng=Random(364)
    total=0
    for M in range(1,17):
        for _ in range(48):
            x=[0]*4
            for j in range(rng.randrange(M+1)):
                x[rng.randrange(4)]+=1
            total+=trial(tuple(x),M,rng)
    print("literal runs, contacts",16*48,total)
