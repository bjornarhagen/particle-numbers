"""Classify the small right stocks by their effect on a single-use branch."""
from fractions import Fraction as Rat
from itertools import product
from blind_comparison import BINARY, P, Q, diff, mul


def response(r):
    v=r[0]+r[1]-r[2]-r[3]
    return Rat(diff(r),v) if v else None


def budget_two():
    right={x for x in product(range(3),repeat=4) if 0<sum(x)<=2}
    right.update(mul(a,b) for a,b in product(BINARY[0],repeat=2))
    return right


if __name__=="__main__":
    ratios={response(x) for x in budget_two()}
    assert ratios=={None,Rat(-1),Rat(-1,2),Rat(0)}
    assert response(P)==response(Q)==1
    for r in sorted(budget_two()):
        print("right, ratio",r,response(r))
