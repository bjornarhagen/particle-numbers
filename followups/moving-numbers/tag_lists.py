"""Exhaust all assigned tag sequences on a short nested chain."""
from itertools import product
from completion_order import self_timed
from length_overlap import original
from receipt_price import price


if __name__=="__main__":
    for d in (1,2,3):
        for K in (2,3,4):
            chain=[original(i,0) for i in range(3,3+K)]
            for B in range(4):
                alphabet=[x for x in product(range(B+1),repeat=d) if sum(x)<=B]
                if any(self_timed([x+t for x,t in zip(chain,ts)]) for ts in product(alphabet,repeat=K)):
                    break
            assert B==price(K,d)
            print("species, lengths, least tag count",d,K,B)
