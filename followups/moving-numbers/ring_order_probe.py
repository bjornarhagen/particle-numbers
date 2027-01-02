"""One forced order, then an ordinary fair-order experiment."""
from fractions import Fraction as F
from ring_hidden_order import BITS, SWAPS, table
from ring_memory import formula
from ring_packet import counts


def probes(bits):
    t = table(bits)
    for (x,y), stock in zip(SWAPS, ("IB","IB","B")):
        word = stock + "".join(s*m for s,m in zip("IABC",t[x][y]))
        yield word, formula(*counts(word))[0]


if __name__ == "__main__":
    seen = set()
    for b in BITS:
        obs = tuple(probes(b))
        v = tuple(z for w,z in obs)
        assert v == (-F(1-b[0],2),-F(b[1],2),b[2]-1)
        seen.add(v)
        print("bits", b, "products and scaled fifth", *(f"{w} {z}" for w,z in obs))
    assert len(seen) == 8
