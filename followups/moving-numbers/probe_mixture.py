"""Two true table clocks per alternative, and a control for repeatable probe orientation."""
from fractions import Fraction as F
from itertools import product
from outcome_clock import signal
from anonymous_probe import mixture


if __name__=="__main__":
    n=0
    for x in product(range(5),repeat=4):
        i,a,b,c=x
        plus=signal((i,a,b+1,c))
        minus=signal((i,a,b,c+1))
        assert tuple(F(u+v,2) for u,v in zip(plus,minus))==mixture(x)
        n+=1
    # With a fixed B addition, raw BC and CC become BBC and BCC.
    assert signal((0,0,2,1))==signal((0,0,1,2))
    assert mixture((0,0,1,1))!=mixture((0,0,0,2))
    print("literal mixture checks",n,"and fixed-probe ambiguity")
