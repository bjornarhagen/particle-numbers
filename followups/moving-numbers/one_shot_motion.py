"""One word per moving pulse train, no full-population allocations."""
from ring_cost import plan
from weight_cost import SIX
from whole_word import packet
from itertools import product


def propagate(letters,positions,R):
    n=2**(len(letters)-1)
    profiles=plan(len(letters)-1)
    x=letters[0]
    for j,y in enumerate(letters[1:]):
        visits=profiles[j][(positions[j+1]-positions[0]-R)%n]
        x=tuple(visits*a for a in packet(SIX,x,y))
    return x


if __name__=="__main__":
    sites=(3,6,12,2,3)
    n=16
    packets=set()
    for letters in product(SIX[0][1:3],repeat=5):
        x=SIX[0][0]
        for letter in letters:
            x=packet(SIX,x,letter)
        observed=[propagate(letters,sites,r) for r in range(n)]
        assert observed.count((0,0,0,0))==15
        assert tuple(map(sum,zip(*observed)))==tuple(n*a for a in x)
        packets.add(max(observed))
    print("different nonempty outputs",len(packets),"identical zero outputs",15*len(packets))
    assert len(packets)==32
