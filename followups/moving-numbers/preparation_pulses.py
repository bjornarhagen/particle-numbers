"""Count all ordinary XI preparation contacts, then monitor only signed v."""
from itertools import product
from blind_comparison import I, SIMPLE, mul, coords, plus
from contact_reduction import contact


def signed(x):
    return coords(SIMPLE,x)[2]


def progress(x,h):
    y=plus(x,I if h==0 else x)
    v=signed(y)
    step=-1 if h<2 else 3
    while y is not None:
        yield (signed(y)-v)//step
        y=contact(y,h,h)


if __name__=="__main__":
    states=0
    for x in product(range(4),repeat=4):
        n=sum(x)*sum(I)
        assert mul(x,I)==x
        v=signed(x)
        for y in product(*(progress(x,h) for h in range(4))):
            ready=sum(y)==n
            assert ready==(x==y)
            assert (sum(y[:2])==(n+v)//2 and sum(y[2:])==(n-v)//2)==ready
            states+=1
    print("tested four-chamber progress tuples",states)
