"""Two complementary exposures. Recover the entire B,C split with no final pulse."""
from itertools import product
from blind_comparison import SIMPLE, coords, plus, I
from contact_reduction import contact


def read(x):
    return coords(SIMPLE,x)[:3]


def recover(y):
    w,u,v=y
    i=(w+2*v+3*u)//6
    return i,i-u,(w-v)//3


def lower(initial,current):
    w0,u0,v0=initial
    w,u,v=current
    count=(v-v0-w+w0)//3
    return 2*count+int(recover(current)[0]==0)


def explore(x,h):
    root=plus(x,I)
    seen={root}
    todo=[root]
    vals=set()
    while todo:
        y=todo.pop()
        v=lower(read(root),read(y))
        vals.add(v)
        assert v<=x[h]
        nxt=[z for i,j in ((h,h),(0,h)) if (z:=contact(y,i,j)) is not None]
        if not nxt:
            assert v==x[h]
        for z in nxt:
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return vals,len(seen)


if __name__=="__main__":
    cases=states=0
    for x in product(range(6),repeat=4):
        i,a,t=recover(read(x))
        assert (i,a,t)==(x[0],x[1],x[2]+x[3])
        p,k=explore(x,2)
        q,h=explore(x,3)
        for b,c in product(p,q):
            assert b+c<=t
            if b+c==t:
                assert (i,a,b,c)==x
        cases+=1
        states+=k*h
    print("packets, paired snapshots",cases,states)
