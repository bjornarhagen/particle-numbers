"""Two overlapping triangles with an unknown common additive offset."""
from fractions import Fraction as F
from optical_ratios import line


def square(delta=0):
    b = line(2,3)
    return {(3,2):F(1),(8,2):line(2,8)/b,(8,3):line(3,8)/b,
            (4,2):line(2,4)/b,(8,4):line(4,8)/b+delta}


def limits(y):
    a = y[8,3]+y[3,2]
    b = y[8,4]+y[4,2]
    d = y[8,2]
    return abs(a-b)/(a+b),abs(a-b)/(a+b+2*d)


if __name__=="__main__":
    assert limits(square())==(0,0)
    correct,loose = limits(square(F(1,64)))
    assert correct==F(1,217) and loose==F(1,433)
    assert loose<F(1,400)<correct
    print("joint tolerance and spurious separate tolerance",correct,loose)
