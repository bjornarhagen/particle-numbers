"""Search small conserving one-coin merges with an arbitrary contact order."""
from signal_cost import binary_set, size_bound


def candidates(T,k,prefix=(1,)):
    last=prefix[-1]
    if len(prefix)==k:
        if last==T:
            yield prefix
        return
    if T>last*2**(k-len(prefix)):
        return
    for x in sorted({u+v for u in prefix for v in prefix if last<u+v<=T}):
        yield from candidates(T,k,prefix+(x,))


def stall(coins):
    # A partition into proper parts with no compatible pair.
    target=coins[-1]
    S=set(coins)
    def visit(left,index,chosen):
        if left==0:
            return chosen
        for j in reversed(range(index+1)):
            v=coins[j]
            if v<=left and all(v+w not in S for w in chosen):
                result=visit(left-v,j,chosen+(v,))
                if result:
                    return result
        return None
    return visit(target,len(coins)-2,()) if target>1 else None


def best(t):
    plan=None
    for k in range(size_bound(t),len(binary_set(t))+1):
        for s in candidates(t,k):
            plan=plan or s
            if not stall(s):
                return plan,s
    raise AssertionError(t)


if __name__=="__main__":
    for t in range(2,33):
        p,s=best(t)
        if len(p)<len(s) or t in (6,7,32):
            print("target, planned, unscheduled, binary",t,len(p),len(s),len(binary_set(t)),p,stall(p),s)
