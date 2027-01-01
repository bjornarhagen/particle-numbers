"""Worst-case errors after every step of the projective addition program."""
from math import asinh,exp
from itertools import product


def gain(r):
    return exp(-asinh(1/(2*r)))


def margin(n,r):
    k=gain(r)
    return 1/sum((2*r+2*t+1)*k**(-t) for t in range(1,n+1))


def extreme(n,r):
    k=gain(r)
    eta=margin(n,r)
    states=[(0,1,0)]
    for _ in range(n):
        states=[(k*(x+op*d/r)+i*eta,k*d+j*eta,total+op)
                for x,d,total in states for op,i,j in product((-1,1),repeat=3)]
    return max(abs(r*x/d-s) for x,d,s in states)


for n in range(1,7):
    assert abs(extreme(n,n)-0.5)<1e-10
print("all operation signs and error corners through six updates")
for n in [1,5,10,50,100,500]:
    print("N, r=N margin, N squared times margin",
          n,f"{margin(n,n):.8g}",f"{n*n*margin(n,n):.8g}")
