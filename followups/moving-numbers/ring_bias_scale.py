"""Can a weight measurement also calibrate partial direction bias?"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_packet import counts,engine,diff


def contrast(L,H,n,v,k,bias):
    return F(v*v*k*k*bias*bias*H*(H-1-L),2*n)


if __name__=="__main__":
    checks=0
    for n,v,k,bias in ((3,1,1,1),(5,2,3,F(1,2)),(6,1,2,1)):
        read,zero=engine(n,v,k,bias),engine(n,v,k,0)
        for size in range(2,5):
            for w in combinations_with_replacement("IABC",size):
                w="".join(w)
                i,a,b,c=counts(w)
                z=diff(read(w,4),zero(w,4))
                assert z[0]==contrast(i+a,b+c,n,v,k,bias),(w,z)
                assert not any(z[2:]) and z[0]==-z[1]
                checks+=1
        read.clear()
        zero.clear()
    print("fourth derivative controls",checks)
