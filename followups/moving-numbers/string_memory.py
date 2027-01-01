"""Impulse transport on a free discrete string. Each link is reciprocal."""
from itertools import product
from fractions import Fraction as F


def string(forcing,length,speed2=1,pin=0):
    x=[0]*length
    v=x.copy()
    impulse=0
    for q in forcing:
        v[0]+=q-pin*x[0]
        impulse+=q-pin*x[0]
        for i in range(length-1):
            f=speed2*(x[i+1]-x[i])
            v[i]+=f
            v[i+1]-=f
        x=[z+u for z,u in zip(x,v)]
        assert sum(v)==impulse
        yield x


def main():
    n=0
    for small in product((-1,0,1),repeat=5):
        q=list(small)+[0]*19
        for length in (2,3,6,10):
            for t,row in enumerate(string(q,length),1):
                for j,z in enumerate(row):
                    # Images at distances j, 2L-1-j, 2L+j, 4L-1-j, ...
                    assert z==sum(sum(q[:max(0,t-r)]) for m in range(t//(2*length)+1)
                                  for r in (2*length*m+j,2*length*(m+1)-1-j))
            n+=1
    print("signed streams and free lengths",n)
    for L in (4,8,16):
        q=[1]+[0]*(2*L)
        for j in (0,L//2,L-1):
            u=[row[j] for row in string(q,L)]
            assert u.index(1)==j
            assert u.index(2)==2*L-1-j
            print("length, site, first unit time, first double time",
                  L,j,u.index(1)+1,u.index(2)+1)
    q=[1]+[0]*6
    for k,p in [(1,0),(F(99,100),0),(1,F(1,100))]:
        u=[row[2] for row in string(q,10,k,p)]
        assert (u[2:]==[1]*5)==(k==1 and p==0)
        print("stiffness, pin, signal",str(k),str(p),[round(float(x),6) for x in u])


if __name__=="__main__":
    main()
