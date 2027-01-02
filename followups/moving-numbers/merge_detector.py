"""Order-independent exact threshold under a promised upper bound."""
from itertools import product
from blank_stock import mini


def levels(T):
    assert T>=1
    return tuple(j for j in range(T.bit_length()) if T>>j&1)


def supply(events,M):
    p,q,r,s,e=events
    return (q+r+s,q,p+e)+(0,)*((4*M).bit_length()-3)


def value(bank):
    return sum(n<<j for j,n in enumerate(bank))


def moves(state,bits):
    bank,h=state
    for j,n in enumerate(bank[:-1]):
        if n>=2:
            b=list(bank)
            b[j]-=2
            b[j+1]+=1
            yield tuple(b),h
    if h<len(bits) and bank[bits[h]]:
        b=list(bank)
        b[bits[h]]-=1
        yield tuple(b),h+1


def drain(bank,T,reverse=False):
    assert value(bank)<=T
    bits=levels(T)[::(-1 if reverse else 1)]
    s=bank,0
    count=0
    while True:
        nexts=list(moves(s,bits))
        if not nexts:
            return s[1]==len(bits),count
        s=nexts[-1 if reverse else 0]
        count+=1


if __name__=="__main__":
    cases=0
    for M in range(1,13):
        for x in product(range(M+1),repeat=4):
            if sum(x)>M:
                continue
            z=mini(x)+(M-sum(x),)
            bank=supply(z,M)
            assert value(bank)==4*M and sum(bank)==M+3*x[0]+2*(x[2]+x[3])
            for rev in (False,True):
                assert drain(bank,4*M,rev)==(True,sum(bank))
            for j,k in enumerate(z):
                if k:
                    b=supply(z[:j]+(k-1,)+z[j+1:],M)
                    assert not drain(b,4*M)[0]
            cases+=1
    print("packets with every single omission",cases)
    for M in (1,3,4,12,16,1000,1000000):
        L=(4*M).bit_length()
        print("capacity, levels, captures, pair rules",M,L,len(levels(4*M)),L-1+len(levels(4*M)))
