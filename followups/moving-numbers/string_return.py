"""Exact characteristic transport for a string with unit-width rectangular controls."""
from fractions import Fraction as Q

D=27
P=2*D
ports=(9,18)


def pulse(s,first,last,amp,delay):
    def pair(j):
        return amp*(int(j==first)-int(j==last))
    return pair(s)-pair(s-P-delay)


def contact(a,b,waves,sign=1,delay=0,second=3):
    right,left=waves
    assert sum(right)==sum(left)
    drive=[Q(0),Q(0)]
    work=[Q(0),Q(0)]
    peak=0
    for t in range(2*P):
        h=[pulse(t-9,1,5,2,delay),pulse(t-18,second,7,-sign,delay)]
        r=[-left[0]]+right[:-1]
        l=left[1:]+[-right[-1]]
        for j,(x,m,k) in enumerate(zip(ports,(a,b),h)):
            if not k: continue
            f=-Q(m)*k
            displacement=sum(left[:x])-sum(right[:x])
            velocity=right[x-1]+left[x]+f/2
            drive[j]+=k*(displacement+velocity/2)
            work[j]-=f*velocity
            r[x]+=f/2
            l[x-1]+=f/2
        right,left=r,l
        peak=max(peak,max(map(abs,r)),max(map(abs,l)))
    return drive,work,(right,left),peak


def initial():
    r=[Q(i%5-2,8) for i in range(D)]
    return r,r[::-1]


def energy(waves):
    return sum(v*v for row in waves for v in row)


if __name__=="__main__":
    waves=initial()
    n=0
    for a in range(-3,4):
        for b in range(-3,4):
            for s in (-1,1):
                c,w,line,p=contact(a,b,waves,s)
                assert c==[s*b,s*a] and line==waves and w==[0,0]
                n+=1
    print("warm line tests",n)
    for late,start in ((0,3),(0,1),(1,3)):
        c,w,line,p=contact(2,-3,waves,delay=late,second=start)
        assert sum(w)+energy(line)-energy(waves)==0
        print("delay, opening",late,start,"drive",*c,"work",*w,"restored",line==waves)
