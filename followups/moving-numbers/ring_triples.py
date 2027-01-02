"""Compute the size-two and size-three interaction contrasts, then try larger packets."""
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from ring_packet import engine, diff, signals, baseline, fifth

read=engine(5)
def full(w):
    return signals(diff(read(w,5),read(baseline(w),5)))

for w in ("BC","IBC","ABC","BBC","IAB","AAB","ABB"):
    z=full(w)
    if len(w)==3:
        for sub in combinations(w,2):
            z=diff(z,full("".join(sub)))
    print(w,"after removing pair effects",*[str(5**(len(w)-1)*x) for x in z])
for w in ("AABC","IABC","ABBC","IBCC","AAAB","BBCC"):
    assert full(w)==fifth(w,5)
read.clear()
print("six whole four-particle checks passed")
