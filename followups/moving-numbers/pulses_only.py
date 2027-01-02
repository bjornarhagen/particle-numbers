"""Remove v altogether. The exposed preparation count plus pulses is enough."""
from itertools import product
from blind_comparison import I, plus
from contact_reduction import contact


if __name__=="__main__":
    for x in product(range(6),repeat=4):
        counts=[]
        for h in range(4):
            y=plus(x,I if h==0 else x)
            steps=0
            while True:
                y=contact(y,h,h)
                if y is None:
                    break
                steps+=1
            counts.append(steps)
        assert tuple(counts)==x and sum(counts)==sum(x)
    print("pulse-only checks",6**4)
