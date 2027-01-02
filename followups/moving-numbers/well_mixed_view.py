"""Universal exchange-symmetric stocks and the third-copy control."""
from itertools import product
from one_view import weight
from second_drop import observation, decode


def sample(x,k=1,p=1):
    i,a,b,c=x
    return k*i,k*a,k*b+p,k*c+p


def restore(x,k,s,m):
    w,d,r,K,J=observation(sample(x,k),s,m)
    i,a,b,c=decode((w,d,r,K,None if k==3 else J),s,m)
    assert not any(v%k for v in (i,a,b-1,c-1))
    return i//k,a//k,(b-1)//k,(c-1)//k


if __name__=="__main__":
    count=0
    for x in product(range(4),repeat=4):
        i,a,b,c=x
        for k in (1,3):
            for s,m in ((2,1),(1,2)):
                assert restore(x,k,s,m)==(i,a,max(b,c),min(b,c))
                count+=1
    print("recoveries",count)
    for k in (1,2,3):
        y=sample((1,2,3,4),k)
        print("copies, weight, contrast",k,weight(y),sum(y[2:])-(y[2]-y[3])**2)
