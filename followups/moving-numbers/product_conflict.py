"""An exact composition test. The hidden offset is the only correction needed."""
from weight_cost import SIX
from whole_word import packet
from prepare_length import change, relabel
from order_capacity import encode, limit
from length_overlap import original


def adjustment(i,j,L):
    return change(i+j,L)-(-1)**i*change(j,L)-2**j*change(i,L)


if __name__=="__main__":
    L=18
    assert limit(9)>=L
    for a in range(2**9):
        for b in (0,1,137,511):
            x,y=encode(9,a,L),encode(9,b,L)
            z=packet(SIX,x,y)
            direct=packet(SIX,original(9,a),original(9,b))
            corrected=relabel(z,adjustment(9,9,L))
            assert corrected==relabel(direct,change(18,L))
            assert z!=corrected
    print("tests, correction to the A count",2**9*4,adjustment(9,9,L))
