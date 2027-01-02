"""Direct scalar classification for both tables and the common invisible packet."""
from itertools import product
from weight_cost import SIX, WEIGHTS
from three_readings import BINARY, SIMPLE, coords


def preserves(T,w):
    return all(sum(x*y for x,y in zip(T[i][j],w))==w[i]*w[j]
               for i,j in product(range(4),repeat=2))


if __name__=="__main__":
    for T,candidates in ((BINARY,SIMPLE),(SIX,WEIGHTS)):
        matched={r for r in candidates[:3] if preserves(T,r)}
        assert len(matched)==3 and sum(min(r)>0 for r in matched)==1
        H=(1,1,1,1)
        assert coords(candidates,H)[1:3]==(0,0)
        print("characters, all-species readings",sorted(matched),coords(candidates,H)[:3])
