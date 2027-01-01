"""Look through all cap-two rules, keeping those that read A and B as two."""
from itertools import product
from blind_tables import mixing, table, associative, basis
from mixing_reader import act


def weighted():
    outputs=[v for v in product(range(3),repeat=3) if v[0]+2*sum(v[1:])==4]
    for z in product(outputs,repeat=4):
        if mixing(table(z)):
            yield z


def ordered(c):
    x,y=(c,0,1),(c,1,0)
    return table((x,x,y,y))


def total(n):
    return (2**n-(-1)**n)//3


if __name__=="__main__":
    I,A,B=basis(3)
    laws=list(weighted())
    neither=[z for z in laws if z[1]!=z[2] and not associative(table(z))]
    T=ordered(2)
    assert any(table(z)==T for z in neither)
    print("mixing at weights 1,2,2 and neither",len(laws),len(neither))
    packet_set={A,B}
    for n in range(1,14):
        t=total(n)
        assert packet_set=={(2*total(n-1),a,t-a) for a in range(t+1)}
        if n in (3,6,12,13):
            print("length, states, total, value",n,len(packet_set),2*total(n-1)+t,2**n)
        packet_set={act(T,x,y) for x in packet_set for y in (A,B)}
