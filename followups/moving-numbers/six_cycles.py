"""Laws supporting arbitrary positive polynomial preparations and paired contacts."""
from itertools import product
from six_receiver import collide
from weight_cost import SIX
from whole_word import packet


if __name__=="__main__":
    x=(2,2,2,2)
    for e in SIX[0]:
        assert min(packet(SIX,x,e))>=2 and min(packet(SIX,e,x))>=2
    for j,k in product(range(1,4),repeat=2):
        y=collide(x,j,k)
        z=collide(y,k,j) if j!=k else y
        assert min(z[1:])>=2
        print("pair, net A/B/C changes",j,k,tuple(a-b for a,b in zip(z[1:],x[1:])))
