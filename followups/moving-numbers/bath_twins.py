"""Verify the deceptive pair directly and undo a second, tilted preparation."""
from itertools import product
from blind_tables import table, basis, mixing
from mixing_reader import act


if __name__=="__main__":
    I,A,B=basis(3)
    T=table((I,B,B,(1,1,0)))
    S=table((B,I,I,(0,1,1)))
    assert mixing(T) and mixing(S)
    u,v=(1,1,1),(1,1,2)
    for x in product(range(5),repeat=3):
        assert act(T,u,x)==act(S,u,x)
        assert act(T,x,u)==act(S,x,u)
    for law in (S,T):
        for x in basis(3):
            m,n=act(law,u,x),act(law,v,x)
            bx=tuple(b-a for a,b in zip(m,n))
            ax=tuple(a-b-c for a,b,c in zip(m,bx,x))
            assert (ax,bx)==(act(law,A,x),act(law,B,x))
    assert act(T,v,A)!=act(S,v,A)
    print("125 packets, both sides match. Second preparation separates.")
