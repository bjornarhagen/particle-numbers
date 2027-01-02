"""Exact step survival on an absorbing interval, with a lazy Euler kernel."""
from itertools import product


def steps(n,j,m):
    # Common denominator 32 per step. Clockwise fraction (8+j)/16.
    f=[0]+[1]*(n-1)+[0]
    for _ in range(m):
        f=[0]+[16*f[i]+(8+j)*f[i+1]+(8-j)*f[i-1] for i in range(1,n)]+[0]
        assert all(f[i]**2>=f[i-1]*f[i+1] for i in range(1,n))
        assert all(f[i]>=f[n-i] for i in range(1,n//2+1))
        yield f


def conv(f,g,s):
    return sum(x*g[s-i] for i,x in enumerate(f) if 0<=s-i<len(g))


if __name__=="__main__":
    checks=0
    for n in range(2,29):
        prev=None
        for j in range(9):
            traj=list(steps(n,j,24))
            vals=list(map(sum,traj))
            if j:
                assert all(b<=a for a,b in zip(prev,vals))
                assert all((b<a)==(n>2) for a,b in zip(prev[1:],vals[1:]))
            prev=vals
            for f,g in product(traj,repeat=2):
                assert conv(f,g,n-1)>=conv(f,g,n+1)
                checks+=1
    print("integer convolution comparisons",checks)
