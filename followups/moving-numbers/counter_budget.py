"""Check the tight count-only code by enumerating all four-part compositions."""
from itertools import product
from observer_scope import shell, fresh
from one_view_damage import neighbours


if __name__=="__main__":
    for W in range(1,19):
        n,T=shell(W)
        assert len({fresh(x) for x in neighbours(W)})==n
        def count(t):
            return sum(a+b+c<=t for a,b,c in product(range(t+1),repeat=3))
        assert count(T-1)<n<=count(T)
    print("direct and unrestricted codes checked through W",W)
