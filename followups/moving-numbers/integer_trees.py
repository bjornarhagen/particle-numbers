"""All A, weights 1,2,2. Use packets to check the signed subset sums."""
from integer_memory import total, ordered
from mixing_reader import act
from blind_tables import basis


def coeff(i):
    return (-1)**i*2*total(i-1)


def signed(n):
    out={1}
    for i in range(1,n):
        out|={x+coeff(i) for x in out}
    return out


if __name__=="__main__":
    T=ordered(2)
    packets=[set(),{basis(3)[1]}]
    for n in range(2,14):
        reachable={act(T,x,y) for i in range(1,n) for x in packets[i] for y in packets[n-i]}
        packets.append(reachable)
        z={(-1)**(n+1)*(x[1]-x[2]) for x in reachable}
        assert z==signed(n) and len(z)==(total(n)+1)//2
        if n in (3,6,10,12,13):
            print("length, states, min z, max z",n,len(z),min(z),max(z))
