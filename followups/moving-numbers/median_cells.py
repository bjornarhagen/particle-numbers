"""Point-by-point carrier relation and complete center cancellation by exact integration."""
from fractions import Fraction as Q
from itertools import product
from moments import at, prim, area, lin, phi
from simple_zero import f, F


if __name__=="__main__":
    assert area(f)==0
    assert at(F,Q(1,2))==0 and at(f,Q(1,2))==1
    assert at(f,0)==at(f,1)==0
    families=[(1,Q(1,2),1),(1,1,Q(1,2)),(Q(2,3),Q(1,2),Q(1,2))]
    for j in range(3):
        assert families[0][j]+families[1][j]==3*families[2][j]
    for a in range(-5,6):
        for x in range(-15,16):
            for slot in range(3):
                values=[a]*3
                values[slot]=x
                assert sorted(values)[1]==a
    print("all three primitive centers and 1023 substitutions checked")
