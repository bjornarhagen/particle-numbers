"""A recursive writer for every allowed signed count."""
from integer_trees import coeff, signed
from integer_memory import ordered
from mixing_reader import act
from blind_tables import basis


def witness(n,z):
    T=ordered(2)
    A=basis(3)[1]
    def comb(k):
        x=A
        for _ in range(1,k):
            x=act(T,A,x)
        return x
    low=1+sum(min(0,coeff(i)) for i in range(1,n))
    b=z-low
    chosen=[]
    for i in range(n-1,0,-1):
        c=coeff(i)
        used=b>=abs(c)
        if used:
            b-=abs(c)
        if c and used!=(c<0):
            chosen.append(i)
    assert b==0
    def build(k):
        if not chosen:
            return comb(k)
        j=chosen.pop(0)
        return act(T,build(j),comb(k-j))
    return build(n)


if __name__=="__main__":
    count=0
    for n in range(1,13):
        for z in signed(n):
            x=witness(n,z)
            assert (-1)**(n+1)*(x[1]-x[2])==z
            count+=1
    print("constructed groupings",count)
