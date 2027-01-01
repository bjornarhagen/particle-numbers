"""Independent upper triangular matrices for the characteristic maps."""
from fractions import Fraction as Q
from itertools import product


def compose(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b))
                 for row in a)


def shift(t):
    return ((1,0,t),(0,1,0),(0,0,1))


def shear(t):
    return ((1,0,0),(t,1,0),(0,0,1))


def up(t):
    return ((1,0,0),(0,1,t),(0,0,1))


if __name__=="__main__":
    for i,j in product(range(-10,11),repeat=2):
        x,y=Q(i,3),Q(j,7)
        assert compose(up(x),up(y))==up(x+y)
        m=compose(shear(y),shift(x))
        assert m[1][2]==x*y
        assert compose(shift(-x),compose(shear(-y),m))==up(0)
        assert compose(shear(-y),compose(shift(-x),m))==up(x*y)
    print("441 affine maps, their reversals and commutators")
