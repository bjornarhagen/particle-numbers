"""Launch travelling steps and read their gaps. Standard library only."""
from collections import Counter
from itertools import product
from bounded import edge_kick
from ranks import ranks, snapshot


def initial(w,h,where):
    u=Counter(where)
    z=0
    x=[]
    for i in range(-w,w+1):
        x.append(h*i+z)
        z+=u[i]
    return x


def compare(right,left,h,cap):
    model=ranks(right,left)
    stop=(left[-1]-right[-1]+len(right)+len(left))//2+4
    w=stop+max(abs(right[-1]),abs(left[-1]))+stop+4
    p=initial(w,h,[r-1 for r in right]+[i+1 for i in left])
    x=initial(w,h,right+left)
    peak=0
    for t in range(stop+1):
        target=snapshot(model,t)
        peak=max(peak,max(target.values()))
        for j in range(-w+t,w-t):
            if x[j+1+w]-x[j+w]-h!=target[j]:
                return t,peak
        y=[2*i-k for i,k in zip(x,p)]
        for j in range(2*w):
            f=edge_kick(x[j+1]-x[j],24,cap)
            y[j]+=f
            y[j+1]-=f
        p,x=x,y
    return None,peak


def plateau(h,cap):
    f=lambda k:edge_kick(k,24,cap)
    for i in range(1,24*cap+2):
        if f(h+i)!=f(h)+1:
            return i-1
    return float("inf")


def main():
    for h,cap in [(45,20),(2,20),(47,2),(71,3)]:
        print("spacing",h,"cap",cap,"safe height",plateau(h,cap))
    assert max(plateau(h,20) for h in range(-480,481))==6
    assert [h for h in range(-480,481) if plateau(h,20)==6]==[-9,2]
    print("spacings -9 and 2 give six among signed integer spacings")
    # An exact failure criterion for finite, nonnegative hypothetical stacks.
    for h,cap in [(45,20),(2,20),(47,2)]:
        ok=total=maximum=0
        for n,m in product(range(1,4),repeat=2):
            for gaps in product((1,2,3),repeat=n+m-1):
                y=[0]
                for g in gaps:
                    y.append(y[-1]+g)
                r,l=y[n-1::-1],y[n:]
                model=ranks(r,l)
                last=(l[-1]-r[-1]+n+m)//2+4
                witness=next((t+1 for t in range(last)
                              if max(snapshot(model,t).values())>plateau(h,cap)),None)
                first,peak=compare(r,l,h,cap)
                assert first==witness
                ok+=int(first is None)
                maximum=max(maximum,peak)
                total+=1
        print(h,cap,"exact",ok,"of",total,"peak reached before or at stop",maximum)
    print("close pair in gaps",compare([0,-2],[10],45,20))
    for n in (1,2,3,4,10,32):
        r=list(range(0,-n,-1))
        l=list(range(10,10+n))
        row=[]
        for h,c in [(45,20),(2,20),(47,2)]:
            row.append(compare(r,l,h,c))
        assert row[2]==(None,2*n)
        print("packed per side",n,"first wrong tick and peak",row)


if __name__=="__main__":
    main()
