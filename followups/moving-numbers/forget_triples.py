"""Compare the exact classes of observations under any one-step continuation."""
from itertools import product


def times(x,y):
    return tuple(sum(x[i]*y[k-i] for i in range(k+1)) for k in range(len(x)))


def vectors(n,d):
    return product(range(-n,n+1),repeat=d)


if __name__ == "__main__":
    for n in (1,2,4):
        basis = [(1,0,0),(0,1,0),(0,0,1)]
        for k in range(3):
            states = {}
            for x in vectors(n,3):
                signature = tuple(times(x,t)[k] for t in basis)
                assert signature[:k+1]==x[:k+1][::-1]
                assert states.setdefault(signature,x[:k+1])==x[:k+1]
            count = (2*n+1)**(k+1)
            assert len(states) == count
            print("capacity, final degree, states, bits",n,k,count,(count-1).bit_length())
    t = (0,1,0)
    assert times(t,t)==(0,0,1) and times(times(t,t),t)==(0,0,0)
    for x,y,z in product(vectors(1,3),repeat=3):
        assert times(times(x,y),z)==times(x,times(y,z))
    print("signed triples regrouped",27**3)
