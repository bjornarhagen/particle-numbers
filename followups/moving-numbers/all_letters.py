"""Compare actual packet products on every eligible pair of small input packets."""
from itertools import combinations, product
from three_readings import coords, SIMPLE, BINARY
from whole_word import packet


if __name__=="__main__":
    sets={}
    for x in product(range(4),repeat=4):
        w,u,v,h=coords(SIMPLE,x)
        sets.setdefault((w,u,v),[]).append(x)
    tried=passed=0
    for (w,p,q),xs in sets.items():
        for a,b in combinations(xs,2):
            tried+=1
            states={BINARY[0][0]}
            for _ in range(6):
                states={packet(BINARY,x,y) for x in states for y in (a,b)}
            ok=p*q!=0 and abs(p)!=abs(q)
            assert ok==(len(states)==64)
            passed+=ok
    print("eligible packet pairs, all 64 strings retained",tried,passed)
