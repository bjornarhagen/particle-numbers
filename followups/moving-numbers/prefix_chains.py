"""Exhibit a prefix chain made of true products, then audit all small pairs."""
from completion_order import below
from weight_cost import SIX
from whole_word import packet
from length_overlap import original


if __name__=="__main__":
    I,A,B,C=SIX[0]
    x=A
    for _ in range(100):
        y=packet(SIX,x,A)
        assert below(x,y) and x!=y
        x=y
    print("nested chain length",101)
    for n in range(1,9):
        relations=sum(below(original(n,i),original(n+1,j))
                      for i in range(2**n) for j in range(2**(n+1)))
        assert relations==(6 if n==1 else 2**(2*n+1))
        print("adjacent lengths, comparable pairs",n,n+1,relations)
