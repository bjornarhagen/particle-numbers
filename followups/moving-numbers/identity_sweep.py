"""Add identical numbers of identity particles without changing a single rule."""
from three_readings import BINARY, SIMPLE, coords
from whole_word import packet


def pair(t):
    return (t,0,1,0),(t,0,0,1)


def read(h,n,t):
    assert t>=2
    q=t-1
    z=(h+t**n-q**n)//2
    s=""
    for k in range(n-1,-1,-1):
        step=q**k
        on=z%t!=0
        s+="L" if on else "R"
        if on:
            z-=step
        assert z%t==0
        z//=t
    assert z==0
    return s


if __name__=="__main__":
    for t in range(6):
        words={"":BINARY[0][0]}
        for n in range(1,11):
            words={s+c:packet(BINARY,x,y) for s,x in words.items() for c,y in zip("LR",pair(t))}
            for s,x in words.items():
                w,u,v,h=coords(SIMPLE,x)
                assert (w,u,v)==((t+2)**n,t**n,(t-1)**n)
                assert sum(x)*3==2*w+v
                if t>=2:
                    assert read(h,n,t)==s
        print("added identities, states, particles at ten",t,len(set(words.values())),sum(x))
