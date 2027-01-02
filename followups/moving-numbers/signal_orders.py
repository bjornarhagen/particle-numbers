"""All terminal multisets at exact target. May use any compatible sum."""
from signal_cost import binary_set, successors


def outcomes(coins,T):
    todo=[(1,)*T]
    seen=set()
    ends=set()
    while todo:
        x=todo.pop()
        if x in seen:
            continue
        seen.add(x)
        moves=set(successors(x,coins))
        if moves:
            todo.extend(moves-seen)
        else:
            ends.add(x)
    return ends,len(seen)


if __name__=="__main__":
    total=0
    for T in range(1,33):
        ends,n=outcomes(binary_set(T),T)
        assert ends=={(T,)}
        total+=n
    print("reachable multisets",total)
