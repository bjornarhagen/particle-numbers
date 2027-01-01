"""Validate the tail estimate and common-output relation in the speed proof."""
from fractions import Fraction as Q


def reverse(c,g0,g1,g2,n):
    x={0:g0,1:g1,2:g2}
    for j in range(-1,-n-1,-1):
        x[j]=(4*c-x[j+1]-x[j+3])/2
    return x


if __name__=="__main__":
    for c,r,s,t in [(1,0,2,0),(0,-1,1,5),(-7,3,3,0)]:
        # Eliminate the two modes with z^2-z+2=0.
        c,r,s,t=map(Q,[c,r,s,t])
        a=(t-s+2*r-2*c)/4
        x=reverse(c,r,s,t,160)
        for j,y in x.items():
            e=y-c-a*(1 if j%2==0 else -1)
            assert abs(e)**2<=1000*Q(2)**j
        print("mean, even, odd, residual at -160",c,c+a,c-a,float(abs(x[-160]-c-a)))
    for n in (8,40,200):
        for j in range(n):
            b=Q(j,n)
            u=-Q(n,2)
            assert 1+u*b==-1+u*(b-Q(4,n))
    print("same observed point at shifted b")
