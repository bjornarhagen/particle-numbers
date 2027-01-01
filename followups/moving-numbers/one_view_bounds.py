"""A count of packets at fixed weight against bounds for few change counters."""


def fibre(W):
    return sum((s+1)*(W-2*s+1) for s in range(W//2+1))


def signed_blind(x):
    i,a,b,c=x
    return i-a,i+a-b-c


if __name__=="__main__":
    for m in (1,2,8,16,64,256,2048):
        W=4*m
        assert fibre(W)>=(m+1)**3
        print("weight, packets, bound for three counters with 4W+1 range",
              W,fibre(W),(4*W+2)**2)
    assert fibre(8192)>(4*8192+2)**2
    for x in ((0,0,0,0),(1,4,2,8),(4,2,3,1)):
        assert signed_blind(x)==signed_blind(tuple(n+1 for n in x))
