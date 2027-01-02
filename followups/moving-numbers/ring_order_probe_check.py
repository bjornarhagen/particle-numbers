"""Use the full spatial generator, then an independent light-first triple recursion."""
from functools import lru_cache
from itertools import product, combinations
from fractions import Fraction as F
from ring_headings import spatial
from ring_packet import baseline
from ring_hidden_order import BITS
from ring_order_probe import probes


def two_losses(n, word, a_first):
    # A triple with one heavy. B/C are equivalent here.
    @lru_cache(None)
    def calc(s,r):
        if r == 0:
            return int(len(s)==1)
        if len(s)==1:
            return 0
        total = 0
        for i,(x,j,d) in enumerate(s):
            t = s[:i]+s[i+1:]+((x,(j+d)%n,d),)
            total += 2*(calc(tuple(sorted(t)),r-1)-calc(s,r-1))
        for i,k in combinations(range(len(s)),2):
            x,j,d = s[i]
            y,h,e = s[k]
            if j != h:
                continue
            z = max(x,y)   # no AA in this calculation
            assert (x,y) != (1,1)
            donors = [u for v,u in ((x,d),(y,e)) if v == z]
            if a_first and {x,y} == {1,2}:
                donors = [-1,1]
            rest = tuple(v for m,v in enumerate(s) if m not in (i,k))
            for sign in donors:
                t = tuple(sorted(rest+((z,j,sign),)))
                total += 2//len(donors)*(calc(t,r-1)-calc(s,r-1))
        return total
    z = sum(calc(tuple(zip(word,(0,j,k),d)),5) for j,k in product(range(n),repeat=2)
            for d in product((-1,1),repeat=3))
    return F(z,8*2**5)


if __name__ == "__main__":
    read = spatial(3)
    words = {w:v for b in BITS for w,v in probes(b)}
    for w,v in words.items():
        assert 9*(read(w,5)[0]-read(baseline(w),5)[0]) == v
    print("spatial tests", len(words))
    for n in (3,4,5):
        ref = two_losses(n,(0,0,2),False)
        a,b = [ref-two_losses(n,(0,1,2),first) for first in (True,False)]
        assert (a,b) == (F(1,2),0)
        print("sites, scaled contrasts with and without light priority",n,a,b)
