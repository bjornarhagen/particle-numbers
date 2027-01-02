"""Independent breadth-first check of arbitrary orders in the small cases."""
from itertools import combinations
from signal_cost import successors
from unscheduled_sums import best, stall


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
    checked=0
    for T in range(2,15):
        winners=[]
        for k in range(T-1):
            for inner in combinations(range(2,T),k):
                c=(1,)+inner+(T,)
                buildable={1}
                for v in c[1:]:
                    if any(v-x in buildable for x in buildable):
                        buildable.add(v)
                if len(buildable)<len(c):
                    continue
                works=outcomes(c,T)[0]=={(T,)}
                assert works==(stall(c) is None)
                if works:
                    winners.append(c)
                checked+=1
            if winners:
                break
        assert len(winners[0])==len(best(T)[1])
    print("sets compared",checked)
