"""Optimal single extra pool on unit magnitudes, and why a missing edge can matter."""
from itertools import product, combinations
from reference_cost import measure


def unit_pool(n):
    return tuple(1<<j for j in range(n-1))+((1<<(n-1))-1,)


if __name__=="__main__":
    tests=0
    for n in range(2,15):
        a=unit_pool(n)
        assert sum(a)==2**n-2
        out={abs(a[-1]+sum(u*v for u,v in zip(a,signs))) for signs in product((-1,1),repeat=n-1)}
        assert out==set(range(0,2**n,2))
        tests+=len(out)
    print("single-pool orbits",tests)
    for n in range(2,10):
        pairs=list(combinations(range(n),2))
        for i,j in pairs:
            x=tuple(int(z in (i,j)) for z in range(n))
            y=tuple((-v if z==j else v) for z,v in enumerate(x))
            assert measure(x)!=measure(y)
            for k,l in pairs:
                assert (abs(x[k]+x[l])!=abs(y[k]+y[l]))==((i,j)==(k,l))
    print("fixed pair graphs through size nine")
