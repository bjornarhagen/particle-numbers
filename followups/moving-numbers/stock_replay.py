"""Compare absorption probabilities with a separate forward calculation."""
from fractions import Fraction as F
from collections import defaultdict
from one_view import weight
from unforced_weight import transitions
from change_stock import GRID, mass, bounds


def forward(x,q):
    todo={x:F(1)}
    result=defaultdict(F)
    while todo:
        step=defaultdict(F)
        for y,v in todo.items():
            edges=list(transitions(y))
            total=q+sum(t for _,t in edges)
            result[weight(y)]+=v*q/total
            for z,t in edges:
                step[z]+=v*t/total
        todo=step
    return tuple(result[j] for j in range(weight(x)+1))


if __name__=="__main__":
    for p in (0,1,2):
        for i in (0,1):
            for q in (1,2,4):
                x=(i,6-i,p+2,p)
                assert forward(x,q)==mass(x,q)
    required=min(bounds(1,q)[0] for q in GRID)
    sufficient=min(bounds(0,q)[1] for q in GRID)
    print("18 forward checks, conservative count ratio",float(F(required,sufficient)))
