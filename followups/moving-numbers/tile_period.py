"""Check the individual permutations and an integer extension using centered sites."""
from itertools import product
from packet_tiles import unit, word, read, gate, receive


if __name__=="__main__":
    for m in range(2,14):
        board=list(product(range(m),repeat=2))
        for mode in ("up","right","shear"):
            r=board
            assert sorted(unit(m,r,mode))==board
            for _ in range(m):
                r=unit(m,r,mode)
            assert r==board
    m=19
    for i,j in product(range(-3,4),repeat=2):
        code=read(m,gate(m,word(m,i,1),word(m,j,2),True))
        assert ((code+9)%19)-9==i*j
    r=receive(5,[(0,0)]*5,word(5,2,0),"up")
    assert read(5,r)==0
    assert read(5,gate(5,word(5,2,0),word(5,3,0),True))==1
    print("permutation periods 2..13, centered tests 49, two failure controls")
