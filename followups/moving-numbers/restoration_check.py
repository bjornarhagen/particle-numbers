"""Independently check the signs of the rotation blocks and the signed window weights."""
from math import acos, cos, pi, sin


def turn(x,k,t):
    # x' = x cross e_k, a negative right-hand rotation.
    a,b=(k+1)%3,(k+2)%3
    z=list(x)
    z[a],z[b]=cos(t)*x[a]+sin(t)*x[b],-sin(t)*x[a]+cos(t)*x[b]
    return z


def block(x,k,t):
    for j,h in [(0,pi),(k,t/2),(0,-pi),(k,-t/2)]:
        x=turn(x,j,h)
    return x


if __name__ == "__main__":
    worst=0
    n=32
    for a in range(-n,n+1):
        for b in range(-n,n+1):
            y=block(block([1,0,0],2,acos(a/n)),1,acos(b/n))
            worst=max(worst,abs(y[0]*n*n-a*b))
    assert worst<1e-10
    print((2*n+1)**2,"rotation pairs, largest edge error",worst)
    from fractions import Fraction as Q
    for j in range(5):
        # Integral over [-1,1] with weight -1/6, with an extra 4/3 on [-1/2,1/2].
        a=Q(0) if j%2 else Q(2,j+1)
        r=a*(Q(4,3*2**(j+1))-Q(1,6))
        assert r == [1,0,0,0,-Q(1,20)][j]
        print("power and signed mean",j,r)
