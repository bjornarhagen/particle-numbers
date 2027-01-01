"""A fixed multiplication-only correction on a pair of ordinary channels."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from itertools import product
from scale_pair import operate, packet, times, plus
from packet_shear import first


def correct(z):
    n,d=z
    mult=plus(packet(2),d,-1)
    return times(n,mult),times(d,mult)


def trace(x,k):
    for _ in range(k):
        x=x*x*(2-x*x)
    return x


if __name__=="__main__":
    n=0
    for u,v in product((Q(-1,4),Q(0),Q(3,4)),repeat=2):
        for d,e in product((Q(5,8),Q(7,8),Q(1)),repeat=2):
            a=packet(u*d),packet(d)
            b=packet(v*e),packet(e)
            for op,target in (("plus",u+v),("times",u*v)):
                c,z=map(first,correct(operate(a,b,op)))
                assert c/z==target and Q(5,8)<=z<=1
                assert z==1-(1-d*e)**2
                n+=1
    print("exact pair cases",n)
    with localcontext() as ctx:
        ctx.prec=60
        gold=(D(5).sqrt()-1)/2
        for x in (D('.6'),gold-D('.0001'),gold+D('.0001'),D('.625')):
            print("start",round(x,9),"after 10 and 30",round(trace(x,10),9),round(trace(x,30),9))
