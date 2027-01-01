"""All pair choices up to ordinary value four, requiring agreement on all three readings."""
from itertools import product, combinations
from three_readings import BINARY, SIMPLE, coords
from whole_word import packet


if __name__=="__main__":
    packets=[x for x in product(range(5),repeat=4) if coords(SIMPLE,x)[0]<=4]
    for W in range(1,5):
        pairs=[(x,y) for x,y in combinations(packets,2)
               if coords(SIMPLE,x)[:3]==coords(SIMPLE,y)[:3] and coords(SIMPLE,x)[0]==W]
        full=[]
        for x,y in pairs:
            out={BINARY[0][0]}
            for _ in range(4):
                out={packet(BINARY,p,q) for p in out for q in (x,y)}
            if len(out)==16:
                full.append((x,y))
        assert bool(full)==(W==4)
        print("W, eligible, length-four injective",W,len(pairs),len(full))
