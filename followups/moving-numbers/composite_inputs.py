"""A deliberate three-particle letter on the original four-species binary table."""
from three_readings import BINARY, SIMPLE, coords
from whole_word import packet


LETTERS=((2,0,1,0),(2,0,0,1))


def unpack(h,n):
    z=(h+2**n-1)//2
    return "".join("RL"[(z>>i)&1] for i in range(n))


if __name__=="__main__":
    words={"":BINARY[0][0]}
    for n in range(1,13):
        words={s+t:packet(BINARY,x,y) for s,x in words.items() for t,y in zip("LR",LETTERS)}
        for s,x in words.items():
            w,u,v,h=coords(SIMPLE,x)
            assert (w,u,v)==(4**n,2**n,1)
            assert unpack(h,n)==s
            assert 3*sum(x)==2*4**n+1
        if n in (2,3,6,12):
            print("n, words, value, particles",n,len(words),w,sum(x))
