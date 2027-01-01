"""Compare the largest retrievable prefix at fixed final population caps."""
def pure(n):
    return (3*6**n+7*2**n+11*(-1)**n)//21


def extra(n):
    return (2*4**n+1)//3


def capacity(N,B):
    k=0
    while N(k+1)<=B:
        k+=1
    return k


def work(N,n):
    return N(1)*sum(N(k) for k in range(1,n))


if __name__=="__main__":
    for cap in (10,1000,10**6,10**8,10**9):
        print("final budget, pure, prepared",cap,capacity(pure,cap),capacity(extra,cap))
    print("contacts at twelve",work(pure,12),work(extra,12))
