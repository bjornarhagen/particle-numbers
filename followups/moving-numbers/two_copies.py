"""Two products and an addressed collector. All disjoint equal-level pairs allowed."""
from itertools import product
from blind_comparison import A, BINARY, mul
from one_view import weight


def pad(m):
    h=max(1,(m-1).bit_length())
    return tuple(((2**h-m)>>j)&1 for j in range(h+1))


def start(x,m):
    assert 1<=m and sum(x)<=m
    i,a,b,c=x
    z=pad(m)
    return b,c,(z[0]+i+a+m-sum(x),)+z[1:]


def moves(state):
    b,c,z=state
    if b:
        yield b-1,c,(z[0]+1,)+z[1:]
    if c:
        yield b,c-1,(z[0]+1,)+z[1:]
    for j,n in enumerate(z[:-1]):
        if n>=2:
            yield b,c,z[:j]+(n-2,z[j+1]+1)+z[j+2:]


def check(state):
    stack=[state]
    seen=set()
    while stack:
        s=stack.pop()
        if s in seen:
            continue
        seen.add(s)
        b,c,z=s
        assert b+c+sum(n<<j for j,n in enumerate(z))==1<<(len(z)-1)
        edges=list(moves(s))
        assert bool(z[-1])==(not edges)
        stack.extend(edges)
    return len(seen)


def recover(w):
    a,i,l,r=w
    assert min(w)>=0 and l%3==r%3==0
    return i,a,l//3,r//3


if __name__=="__main__":
    states=packets=0
    for m in range(1,25):
        states+=sum(check(start((0,0,b,c),m)) for b in range(m+1) for c in range(m-b+1))
        for x in product(range(m+1),repeat=4):
            if sum(x)>m:
                continue
            i,a,b,c=x
            assert mul(x,A)==(a,i,b,c)
            assert recover((a,i,3*b,3*c))==x
            packets+=1
    print("packets, state visits grouped by b,c,m",packets,states)
