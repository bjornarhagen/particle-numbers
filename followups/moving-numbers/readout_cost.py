"""Compare exact split counts to a detector which samples one A/B label at a time."""
from weight_cost import SIX
from whole_word import packet
from fibonacci_noise import required


def data(n):
    N=(3*6**n+7*2**n+11*(-1)**n)//21
    return N,(N-(-1)**n)//2


if __name__=="__main__":
    x=SIX[0][1]
    for n in range(1,21):
        N,T=data(n)
        assert sum(x)==N and x[1]+x[2]==T and T%2==1
        if n in (3,6,9,12,16):
            print("letters, particles, informative labels, approximate necessary looks",n,N,T,format(required(T),".6g"))
        x=packet(SIX,x,SIX[0][1])
