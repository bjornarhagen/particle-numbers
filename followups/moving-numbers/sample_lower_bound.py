"""Independent check of the small-price elimination using all basis products."""
from itertools import product
from three_readings import BINARY
from whole_word import packet


def basis(i,j,x):
    return packet(BINARY,packet(BINARY,BINARY[0][i],x),BINARY[0][j])


if __name__=="__main__":
    E=BINARY[0]
    H=(1,)*4
    signs=[]
    for i,j in product(range(4),repeat=2):
        price=(1+i//2)*(1+j//2)
        assert basis(i,j,H)==(price,)*4
        tests=[basis(i,j,x) for x in E]
        if price==2:
            assert any(t[2]%2 for t in tests)
        if price==1:
            assert tests[2][0]+tests[3][0]==0
            signs.append(tuple(t[2] for t in tests))
    assert set(signs)=={E[2],E[3]}
    for s in range(4,10):
        print("cost, possible (active cost, multiplier)",
              s,[(d,(2*s+d)//8) for d in range(4,s+1,2) if (2*s+d)%8==0])
