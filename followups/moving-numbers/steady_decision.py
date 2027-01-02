"""A two-state observer. All obligations exist at launch. A receipt may never arrive."""
from math import prod


def explore(n,delivered):
    todo=[(n,delivered,0,False)]
    seen=set()
    while todo:
        q,left,d,held=state=todo.pop()
        if state in seen:
            continue
        seen.add(state)
        assert left+d+n-q-held==delivered
        nxt=[]
        if left:
            nxt.append((q,left-1,d+1,held))
        if q and not held:
            nxt.append((q-1,left,d,True))
        if d and held:
            nxt.append((q,left,d-1,False))
        if not nxt:
            assert (not held)==(delivered==n)
        todo.extend(nxt)
    return len(seen)


def survival(n,r):
    return prod(j/(j+r) for j in range(1,n+1))


if __name__=="__main__":
    print("state visits",sum(explore(n,d) for n in range(33) for d in range(n+1)))
    for n in (1,10,1000,1000000):
        print("obligations, early risk at ratio .01",n,round(1-survival(n,.01),7))
