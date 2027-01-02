"""Delayed pairs after complementary delivery. All interleavings compressed by type."""
from itertools import product
from two_copies import recover


def successors(state):
    unpaired,waiting,active,done,stock=state
    def step(t,k,by=1):
        return tuple(n+by*(j==k) for j,n in enumerate(t))

    for j,n in enumerate(unpaired):
        if n:
            yield (step(unpaired,j,-1),step(waiting,j) if j<2 else waiting,active,
                   step(done,j) if j>=2 else done,stock)
    for j,n in enumerate(waiting):
        if n and stock:
            yield unpaired,step(waiting,j,-1),step(active,j),done,stock-1
    for j,n in enumerate(active):
        if n and stock:
            yield unpaired,waiting,step(active,j,-1),step(done,j),stock


def visit(x,m,reservoir):
    todo=[(x,(0,0),(0,0),(0,)*4,reservoir)]
    seen=set()
    stalls=0
    while todo:
        state=todo.pop()
        if state in seen:
            continue
        seen.add(state)
        u,w,v,d,r=state
        assert r==reservoir-sum(v)-sum(d[:2])
        assert sum(d)+sum(u)+sum(w)+sum(v)==sum(x)
        available=m-sum(x)+sum(d)
        edges=list(successors(state))
        if available==m:
            i,a,b,c=d
            assert not edges and recover((a,i,3*b,3*c))==x
        if not edges and available<m:
            stalls+=1
        todo.extend(edges)
    return len(seen),stalls


if __name__=="__main__":
    for m in range(1,7):
        states=stalls=0
        for x in product(range(m+1),repeat=4):
            if sum(x)>m:
                continue
            n,f=visit(x,m,m+1)
            assert f==0
            states+=n
            stalls+=visit(x,m,m)[1]
        print("capacity, safe state visits, stalls with one fewer",m,states,stalls)
