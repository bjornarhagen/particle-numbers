"""All heavy encounter orders, two inputs. State includes every passive A output."""
from itertools import product
from blind_comparison import A, BINARY, mul


def pairs(x):
    return x,mul(A,x)


def choices(xs):
    rooms=tuple(r[2:] for x in xs for r in pairs(x))
    for j,r in enumerate(rooms):
        if j%2:
            for k,n in enumerate(r):
                if n:
                    p=mul(A,BINARY[0][k+2]).index(1)-2
                    yield p,remove(rooms,j,k)


def remove(rooms,j,k):
    u,v=rooms[j]
    return rooms[:j]+((u-(k==0),v-(k==1)),)+rooms[j+1:]


def explore(xs,start):
    first,rooms=start
    h=sum(sum(x[2:]) for x in xs)
    stack=[(rooms,first,0,((0,0),)*len(xs),0)]
    seen=set()
    while stack:
        state=stack.pop()
        if state in seen:
            continue
        seen.add(state)
        r,p,side,bins,credits=state
        assert p==first^side
        left=sum(map(sum,r))
        assert left==2*(h-credits)-1+side
        assert (credits==h)==(left==0)
        if left==0:
            for x,z in zip(xs,bins):
                assert z==(x[2+first],x[3-first])
            continue
        assert any(t[p] for t in r)
        for j,t in enumerate(r):
            if t[p]:
                out=BINARY[p+2][p+2]
                assert out[:2]==(1,1) and sum(out[2:])==1
                bins2=list(bins)
                if j%2==0:
                    a,b=bins2[j//2]
                    bins2[j//2]=(a+1-side,b+side)
                stack.append((remove(r,j,p),out.index(1,2)-2,1-side,
                              tuple(bins2),credits+1-side))
    return len(seen)


if __name__=="__main__":
    cases=states=0
    for b,c,d,e in product(range(4),repeat=4):
        xs=((1,2,b,c),(3,4,d,e))
        for x in xs:
            i,a,u,v=x
            assert mul(A,x)==(a,i,v,u)
        for start in choices(xs):
            cases+=1
            states+=explore(xs,start)
    print("initial selections and reachable state visits",cases,states)
