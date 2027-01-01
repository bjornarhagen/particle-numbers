"""Independent check of the reflected sums via the cosine eigenfrequencies."""
from math import cos,pi,sin
from random import Random


def modes(L,j,t):
    # Discrete free path at wave speed 1. Unit impulse at zero, prior rest.
    return (t+2*sum(
        cos(pi*k*(j+0.5)/L)*cos(pi*k*0.5/L)*sin(t*pi*k/L)/sin(pi*k/L)
        for k in range(1,L)))/L


def images(L,j,t):
    return (t+2*L-1-j)//(2*L)+(t+j)//(2*L)


rng=Random(114)
for _ in range(2000):
    L=rng.randrange(1,41)
    j=rng.randrange(L)
    t=rng.randrange(0,10*L+2)
    assert abs(modes(L,j,t)-images(L,j,t))<1e-10
print("independent free-end cosine mode comparisons",2000)
