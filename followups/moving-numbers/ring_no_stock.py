"""Use multiples of a packet for relative arithmetic without reference stock."""
from itertools import product
from ring_triple_stock import candidates,prepare,observe_packet
from ring_light_only import reflect,h
from blind_comparison import ZERO,mul


def read_free(x,k=3):
    assert k>=3
    result=candidates(observe_packet(prepare(x,k,ZERO)),k,ZERO)
    assert set(result)=={x,reflect(x)}
    return result[-1]


def join(x,y):
    u,v=read_free(x),read_free(y)
    if h(u)*h(v):
        j=2 if sum(u)+sum(v)==2 else 1
        packet=prepare(x,j,y)
        w,r,s,_=observe_packet(packet)
        g=j*sum(u)+sum(v)-2
        H=j*sum(u[2:])+sum(v[2:])
        gap2=H*H+8*s/g
        if gap2!=(j*h(u)+h(v))**2:
            v=reflect(v)
        assert gap2==(j*h(u)+h(v))**2
    return u,v


if __name__=="__main__":
    pop=list(product(range(3),repeat=4))
    for k in range(3,11):
        for x in pop:
            read_free(x,k)
    for x,y in product(pop,repeat=2):
        u,v=join(x,y)
        assert (u,v) in ((x,y),(reflect(x),reflect(y)))
        assert mul(u,v) in (mul(x,y),reflect(mul(x,y)))
    print("copies 3 to 10, packets",len(pop),"pairs",len(pop)**2)
