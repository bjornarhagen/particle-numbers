"""The delayed pulse enters the next collision without resetting anything."""
from itertools import product
from random import Random
from collision import evolve,read


def conjunction(bits,step=5,start=5,h=45,shift=0):
    m=len(bits)-1
    j=m*step
    right=[-start] if bits[0] else []
    left=[start+2*step*i+(i-1)+shift for i in range(1,m+1) if bits[i]]
    out=j+2
    tick=start+j+m+2
    width=tick+out+3
    history=evolve(width,h,right,left,tick)
    for t,x in enumerate(history):
        pass
    return read(x,h,out)


def compact(bits):
    """Only a comparison model, never used in the actual chain."""
    delay=0
    for i,bit in enumerate(bits[1:]):
        if bit and (i-delay)%2==0:
            delay+=1
    return delay


def main():
    for n in range(2,9):
        count=0
        for bits in product((0,1),repeat=n):
            y=conjunction(bits)
            assert y==int(all(bits))
            assert y==int(bits[0] and compact(bits)==n-1)
            count+=1
        print("factors",n,"input words",count,"passed")
    rng=Random(9409)
    for n in (9,13,24):
        total=0
        for bits in [(1,)*n]+[tuple(int(i!=j) for i in range(n)) for j in range(n)]+[
                tuple(rng.randrange(2) for _ in range(n)) for _ in range(6)]:
            assert conjunction(bits,step=4,h=48)==int(all(bits))
            total+=1
        print("spacing 48 factors",n,"cases",total)
    for options in (dict(shift=1),dict(h=62)):
        print("all ones",options,conjunction([1,1,1,1],**options))
        assert conjunction([1,1,1,1],**options)==0


if __name__=="__main__":
    main()
