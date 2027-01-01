"""A positive integer realization of an order-sensitive triangular product."""
from three_readings import law, check, coords, det


FULL=law(("4213 4303 2025","4033 4123 2205","2115 2115 4224"))
ROWS=((1,7,7,8),(1,-1,-1,0),(1,2,2,-2),(0,1,-1,0))


def packet(T,x,y):
    return tuple(sum(a*b*T[i][j][k] for i,a in enumerate(x) for j,b in enumerate(y)) for k in range(4))


def decode(h,n):
    z=h+2**n-1
    assert z%2==0 and 0<=z//2<2**n
    return "".join("AB"[1-int(bit) if i%2==0 else int(bit)] for i,bit in enumerate(format(z//2,"0%db"%n)))


if __name__=="__main__":
    check(FULL,ROWS)
    I,A,B,C=FULL[0]
    print("determinant",det(ROWS))
    packets={"":I}
    for n in range(1,13):
        packets={s+y:packet(FULL,x,v) for s,x in packets.items() for y,v in zip("AB",(A,B))}
        for word,x in packets.items():
            w,u,v,h=coords(ROWS,x)
            assert (w,u,v)==(7**n,(-1)**n,2**n)
            assert decode(h,n)==word
        assert len(set(packets.values()))==2**n
        if n in (2,3,4,12):
            x=packets[("AB"*n)[:n]]
            print("length, states, example, particles, w",n,len(packets),x,sum(x),w)
