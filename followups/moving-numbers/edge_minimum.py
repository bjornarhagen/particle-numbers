"""Tail norm reconstruction for a finite sequence of ordered front rotations."""
from math import sin, cos, asin, prod, hypot
from itertools import product


def jumps(inputs,d=1/8):
    # Apply the fixed sign convention Z_i=(-1)^i J_i.
    z=[]
    tail=1.
    for x in inputs:
        z.append(tail*cos(d*x))
        tail*=sin(d*x)
    return z+[tail]


def reconstruct(trailing,d=1/8):
    if not trailing[-1]:
        return 0.
    ans=trailing[-1]
    for i in range(len(trailing)):
        r=hypot(*trailing[i:])
        prev=hypot(*trailing[i-1:]) if i else 1.
        q=min(r/prev,sin(d))
        ans*=asin(q)/(d*q) if q else 1/d
    return ans


if __name__=="__main__":
    vals=(-1,-.5,0,.25,1)
    count=0
    for length in range(1,7):
        for xs in product(vals,repeat=length):
            z=jumps(xs)
            assert abs(hypot(*z)-1)<1e-14
            assert abs(reconstruct(z[1:])-prod(xs))<1e-14
            count+=1
    print("one to six inputs, including signed zeros",count)
