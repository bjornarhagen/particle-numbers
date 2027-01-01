"""Compare kinetic deficit, force moment and potential on actual path trajectories."""
from collections import Counter
from itertools import combinations
from polynomial import prepare, UNIT as M
from bounded import edge_kick
from ranks import ranks


def trajectory(r,l,linear):
    n=len(r)+len(l)
    end=max(l+[1])-min(r+[-1])+n+3
    w=end+max(l+[1])+abs(min(r+[-1]))+3
    p,x=[[z//M for z in prepare(w,r,l,t)] for t in (-1,0)]
    v=[z-u for z,u in zip(x,p)]
    Q=lambda:sum(z*u for z,u in zip(x,v))
    start=Q()
    R,L,_=ranks(r,l)
    cross=Counter((b-a-1)//2 for a in R for b in L)
    deficits=surplus=crowding=0
    for tick in range(end):
        before=Q()
        hf=0
        pop=0
        for i in range(len(x)-1):
            h=x[i+1]-x[i]
            assert h>=0
            f=h if linear else edge_kick(M*h,24,20)//M
            hf+=h*f
            pop+=int(h>0)
            v[i]+=f
            v[i+1]-=f
        x=[u+z for u,z in zip(x,v)]
        sq=sum(u*u for u in v)
        assert Q()-before==sq-hf
        if not linear:
            assert hf==n and sq==n-2*cross[tick]
            assert all(abs(u)<=1 for u in v)
        deficits+=n-sq
        surplus+=hf-n
        crowding+=n-pop
    assert start-Q()==deficits+surplus==2*len(r)*len(l)
    odd=sum((b-a)%2 for a in r for b in l)
    assert deficits==2*(odd if linear else len(r)*len(l))
    return deficits//2,surplus//2,crowding


def main():
    count=0
    for a in range(5):
        for b in range(5):
            for r in combinations(range(-1,-5,-1),a):
                for l in combinations(range(1,5),b):
                    for lin in [False,True]:
                        trajectory(list(r),list(l),lin)
                        count+=1
    print("complete packet pairs in four slots per side, both laws",count)
    print("right, left, linear?, kinetic deficit, force moment excess / 2, crowding")
    for r,l in [([-1],[1]),([-1],[2]),([-2,-3,-4],[2,3]),([-2,-4],[3,5])]:
        for lin in [False,True]:
            print(r,l,lin,*trajectory(r,l,lin))


if __name__=="__main__":
    main()
