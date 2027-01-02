"""Initial visible-event conditioning for both cancellation lines."""
from fractions import Fraction as F
from itertools import product
from ring_packet import counts,fifth,packet
from blind_comparison import BINARY


def relaunch(x,n):
    scale=0
    a=bc=0
    s=j=0
    for r,t in product(range(4),repeat=2):
        w=x[r]*(x[t]-int(r==t))
        if min(r,t)>=2 or not w:
            continue
        scale+=w
        y=tuple(x[z]-(z==r)-(z==t)+BINARY[r][t][z] for z in range(4))
        a+=w*y[1]
        bc+=w*y[2]*y[3]
        u,v=fifth(packet(*y),n)
        s+=w*u
        j+=w*v
    return F(a,scale),F(bc,scale),s/scale,j/scale


def moments(L,H,a,b,c):
    d=L*(L+2*H-1)//2
    return a-F(a*(a-1+H),d),b*c+F(a*(H*(H-1)-4*b*c),2*d)


if __name__=="__main__":
    count=0
    for n,H in product((5,7,13),range(2,8)):
        for L in (H,6*n+19*(H-2)):
            for a,b in product(range(L+1),range(H+1)):
                c=H-b
                x,y,s,j=relaunch((L-a,a,b,c),n)
                assert (x,y)==moments(L,H,a,b,c)
                if L==H:
                    assert j==-x*H/(2*n*n)
                else:
                    assert s==-y/(n*n)
                count+=1
    print("post-event contrast checks",count)
