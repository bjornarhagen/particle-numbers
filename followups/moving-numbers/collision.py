"""Unforced integer chain. Two initial positions specify the whole run."""
from itertools import product
from random import Random

from bounded import edge_kick


def force_table():
    return {i:edge_kick(i,24,20) for i in range(-480,481)}


LAW=force_table()


def start(width,h,right,left):
    # At t=0 a right-moving pulse is at r and was at r-1 at t=-1.
    # Both trains are loaded independently. Velocity is x[0]-x[-1].
    x=[h*i for i in range(-width,width+1)]
    p=x.copy()
    for direction,train in ((1,right),(-1,left)):
        for r in train:
            assert abs(r)<width
            x[width+r]+=1
            p[width+r-direction]+=1
    return p,x


def evolve(width,h,right,left,steps,law=LAW):
    """Simulate all sites, including two free ends. No boundary commands."""
    p,x=start(width,h,right,left)
    for t in range(steps+1):
        yield x
        if t==steps:
            break
        y=[2*u-v for u,v in zip(x,p)]
        for j in range(len(x)-1):
            f=law[min(480,max(-480,x[j+1]-x[j]))]
            y[j]+=f
            y[j+1]-=f
        p,x=x,y


def read(x,h,j):
    return x[len(x)//2+j]-h*j


def signatures():
    # The five force values must give unit transport for a single pulse
    # and the same outer values for the double pulse.
    good=[]
    for h in range(1,481):
        f=[LAW[min(480,h+i)]-LAW[h] for i in range(-2,3)]
        if f[1:4]==[-1,0,1]:
            good.append((h,f[0],f[4]))
    print("unit transport (spacing, outer increments)",good)
    return [h for h,a,b in good if a==-1 and b==1]


def truth(h,offset=0,law=LAW):
    result=[]
    for a,b in product((0,1),repeat=2):
        frames=list(evolve(32,h,[-8]*a,[8+offset]*b,16,law))
        result.append(tuple(read(frames[t],h,j)
                            for t,j in ((8,0),(9,1),(10,1),(13,4))))
    return result


def main():
    good=signatures()
    print("one-tick delay",good)
    goal=[(a+b,a*(1-b),a*b,a*b) for a,b in product((0,1),repeat=2)]
    for h in good:
        assert truth(h)==goal
    print("sum, early right, late right, three links further",truth(45))
    for h in (44,46,62):
        print("spacing",h,truth(h))
        assert truth(h)!=goal
    for offset in (-1,1):
        print("shift left launch by",offset,truth(45,offset))
        assert truth(45,offset)!=goal
    linear={d:(d+2)//5 for d in LAW}
    print("rounded slope 1/5",truth(45,law=linear))
    assert truth(45,law=linear)!=goal
    for h in good:
        for distance in range(3,16):
            for a,b in product((0,1),repeat=2):
                for offset in (0,1):
                    delay=a*b*(offset==0)
                    for t,x in enumerate(evolve(60,h,[-distance]*a,[distance+offset]*b,distance+19)):
                        k=t-distance
                        r=k-delay*(k>=1)
                        l=offset-r
                        for j in range(-20,21):
                            assert read(x,h,j)==a*(j==r)+b*(j==l)
    print("whole protected intervals passed at all selected spacings")


if __name__=="__main__":
    main()
