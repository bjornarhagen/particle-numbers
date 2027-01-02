"""Insert an independent uniform draw before the donor check."""
from fractions import Fraction as F
from ring_hidden_family import family
from ring_four_signatures import shortest


def replace(t,delta):
    q = F(delta,len(t))
    return tuple(tuple(tuple((1-delta)*w+q for w in row) for row in grid) for grid in t)


def response(s,p,delta):
    # [Y+ Y+] [X+] [E], normalized fifth derivative.
    a = shortest(replace(family(s),delta),p)
    b = shortest(replace(family(0),delta),p)
    stacks = ((3,3),(1,),(0,))
    return 4*(a(*stacks)-b(*stacks))


if __name__ == "__main__":
    for delta in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
        for s in (-1,1,3):
            for p in (F(1),F(2,5)):
                assert response(s,p,delta)==-s*p*delta*(1-delta)/200
        print("replacement, normalized shift at s=p=1",delta,response(1,1,delta))
