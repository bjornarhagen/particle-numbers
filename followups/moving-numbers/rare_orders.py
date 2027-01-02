"""All labelled histories after selection from the first of two packets B,B."""
from fractions import Fraction as F
from itertools import permutations
from blind_comparison import BINARY
from pivot_time import two, perfect


def paths(r):
    good=mass=delay=missed=F(0)
    for order in permutations(("X0","X1","Y1")):
        p=2
        counts={2:2,3:1}
        seen={"Y0":1}
        likelihood=F(1)
        time=F(0)
        for k,source in enumerate(order):
            y=2 if source[0]=="X" else 3
            rate=counts[p]+r*counts[5-p]
            time+=1/rate
            likelihood*=(1 if y==p else r)/rate
            counts[y]-=1
            p=BINARY[p][y].index(1,2)
            seen[source]=k%2
        mass+=likelihood
        delay+=likelihood*time
        if seen["X0"]==seen["X1"]:
            good+=likelihood
        elif all(seen["X"+j]!=seen["Y"+j] for j in "01"):
            missed+=likelihood
    assert mass==1 and good==perfect(2,r) and delay==two(r)
    assert missed>0
    return missed


if __name__=="__main__":
    for r in (F(1),F(1,10),F(1,10**6)):
        print("rate and undetected error probability",r,paths(r))
