"""Count descendants under a repeated unweighted bath. Exact integers only."""
from fractions import Fraction as Q
from blind_tables import basis, table, law_list


def act(T,x,y):
    return tuple(sum(x[i]*y[j]*T[i][j][k] for i in range(3) for j in range(3)) for k in range(3))


def descendants(T,x,bath,steps):
    for _ in range(steps):
        x=act(T,bath,x)
    return x


def example(last):
    I,A,B=basis(3)
    return table((I,B,B,last))


if __name__=="__main__":
    I,A,B=basis(3)
    v=(1,1,1)
    T=example((1,1,1))
    U=example((2,2,0))
    for k in (0,1,2,4,8,12):
        ref=sum(descendants(T,I,v,k))
        test=sum(descendants(T,B,v,k))
        ratio=Q(test,ref)
        assert ratio==2-Q(3,2*4**k+1)
        if k:
            assert sum(descendants(U,B,v,k))==2*sum(descendants(U,I,v,k))
        print("layers, I, B, ratio",k,ref,test,round(float(ratio),8))
    for k in range(10):
        assert Q(sum(descendants(U,B,B,k)),sum(descendants(U,I,B,k)))==(4 if k%2 else 1)
    print("B alone alternates one and four")
    error=Q()
    for z in law_list():
        T=table(z)
        counts=[sum(descendants(T,x,v,18)) for x in (I,A,B)]
        w=[Q(c,counts[0]) for c in counts]
        for i,row in enumerate(T):
            for j,x in enumerate(row):
                error=max(error,abs(sum(a*b for a,b in zip(x,w))-w[i]*w[j]))
    print("max observed multiplicative defect after eighteen layers","%.4g"%float(error))
