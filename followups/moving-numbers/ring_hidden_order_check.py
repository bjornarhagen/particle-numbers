"""Count literal product multisets and donor candidates."""
from collections import Counter
from itertools import product
from ring_hidden_order import BITS, table


def get(t, x, y):
    return tuple(i for i, count in enumerate(t[x][y]) for _ in range(count))


if __name__ == "__main__":
    totals = Counter()
    for b in BITS:
        t = table(b)
        failures = 0
        for x,y,z in product(range(4), repeat=3):
            u = Counter(k for i in get(t,x,y) for k in get(t,i,z))
            v = Counter(k for i in get(t,y,z) for k in get(t,x,i))
            failures += u != v
            if (x,y,z) == (1,2,2) and b == (0,0,1):
                assert (u,v) == (Counter((0,1,3)), Counter((0,1,2)))
            data = []
            for a in (t, table((0,0,0))):
                events = Counter()
                for i,j in ((x,y),(y,x)):
                    out = get(a,i,j)
                    indices = tuple(h for h,c in enumerate((x,y)) if c in out)
                    events[out,indices] += 1
                data.append(events)
            assert data[0] == data[1]
        totals[failures] += 1
    assert totals == Counter({0:2,12:2,18:4})
    print("associativity failures and table counts", sorted(totals.items()))
