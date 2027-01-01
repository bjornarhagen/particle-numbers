"""Build indistinguishable one-contact weight histories under all ten choices."""
from itertools import product
from no_orientation import cells
from one_view import weight
from contact_reduction import contact
from blind_comparison import BINARY, mul, plus


def losses(x,k):
    # Choose the orientation that keeps the heavy partner, if relevant.
    i,j=k
    if k in ((1,2),(1,3)):
        i,j=j,i
    total=0
    while True:
        y=contact(x,i,j)
        if y is None:
            return total
        assert weight(x)-weight(y) in (0,1)
        total+=weight(x)-weight(y)
        x=y


if __name__=="__main__":
    x=(2,2,3,1)
    y=(2,2,1,3)
    checks=0
    for l,r,h in product(BINARY[0],repeat=3):
        for k in cells:
            a,b=[plus(mul(l,mul(t,r)),h) for t in (x,y)]
            assert weight(a)==weight(b) and losses(a,k)==losses(b,k)
            checks+=1
    print("one-cell histories",checks)
