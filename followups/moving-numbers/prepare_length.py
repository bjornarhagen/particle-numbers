"""A length-dependent additive change of the A count, no examination of the word."""
from length_overlap import original, totals
from order_capacity import start, encode


def change(n,L):
    return start(n,L)-original(n,0)[1]


def relabel(x,d):
    i,a,b,c=x
    assert a+d>=0 and b-d>=0
    return i,a+d,b-d,c


def receive(x,m,L):
    i,a,b,c=x
    for n in range(m,L+1):
        ii,t,cc=totals(n)
        if (i,a+b,c)==(ii,t,cc) and start(n,L)<=a<start(n,L)+2**n:
            return n,relabel(x,-change(n,L))
    return None


if __name__=="__main__":
    m,L=5,8
    for n in range(m,L+1):
        delta=change(n,L)
        for z in range(2**n):
            x=original(n,z)
            sent=relabel(x,delta)
            assert sent==encode(n,z,L)
            assert receive(sent,m,L)==(n,x)
            for j,t in enumerate(sent):
                if t:
                    damaged=list(sent)
                    damaged[j]-=1
                    assert receive(damaged,m,L) is None
        print("length, A change, final A interval",n,delta,start(n,L),start(n,L)+2**n-1)
