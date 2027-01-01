"""Reassign only the A and B counts, keeping all arithmetic weights fixed."""
from length_overlap import totals


def size(m,L):
    return 2**(L+1)-2**m


def limit(m):
    return (totals(m)[1]+1+2**m).bit_length()-2


def start(n,L):
    return 2**(L+1)-2**(n+1)


def encode(n,z,L):
    i,t,c=totals(n)
    a=start(n,L)+z
    assert 0<=z<2**n and n<=L and 0<=a<=t
    return i,a,t-a,c


if __name__=="__main__":
    for m in (1,2,3,4,5,6,7,8,12):
        L=limit(m)
        assert size(m,L)<=totals(m)[1]+1<size(m,L+1)
        for n in range(m,L):
            small=encode(n,0,L)
            big=encode(n+1,2**(n+1)-1,L)
            assert small[1]>big[1] and small[2]<big[2]
        print("m, largest length, words, capacity",m,L,size(m,L),totals(m)[1]+1)
