"""Witness profiles on a unit-height crossing with shrinking energy."""
from fractions import Fraction as Q


def mean(m):
    # Uniform mean of (1-t²)^m on [-1,1] by integration by parts.
    y=Q(1)
    for i in range(1,m+1):
        y*=Q(2*i,2*i+1)
    return y


if __name__=="__main__":
    for m in (1,4,16,64,256,1024):
        average=mean(m)
        energy=mean(2*m)
        assert 0<average**2<=energy<1
        assert energy**2<=Q(1,2*m+1)
        print("degree, central value, mean, mean square",2*m,1,
              f"{float(average):.6f}",f"{float(energy):.6f}")
