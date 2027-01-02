"""A payload can activate its sibling after casting its vote. Locations retain the vote."""
from itertools import product
from blind_comparison import BINARY


def flip(x):
    return BINARY[1][x].index(1)


def explore(word,seed,twins=None):
    n=len(word)
    if twins is None:
        twins=word
    first=twins[seed]
    # Pivots indexed by their original location. Retain their current species and phase.
    p=tuple((t,0) if i==seed else None for i,t in enumerate(twins))
    todo=[((-1,)*n,p)]
    seen=set()
    defects=0
    while todo:
        votes,pivots=state=todo.pop()
        if state in seen:
            continue
        seen.add(state)
        if -1 not in votes:
            defects+=votes!=tuple(int(t!=first) for t in word)
        for j,t in enumerate(word):
            if votes[j]<0:
                for i,v in enumerate(pivots):
                    if v is None:
                        continue
                    current,phase=v
                    vote=(current!=t)^phase
                    out=BINARY[current][t].index(1,2)
                    todo.append((votes[:j]+(vote,)+votes[j+1:],
                                 pivots[:i]+((out,1-phase),)+pivots[i+1:]))
            elif pivots[j] is None:
                new=flip(twins[j]),1-votes[j]
                todo.append((votes,pivots[:j]+(new,)+pivots[j+1:]))
    return len(seen),defects


if __name__=="__main__":
    states=0
    for n in range(1,6):
        for w in product((2,3),repeat=n):
            for seed in range(n):
                count,bad=explore(w,seed)
                assert bad==0
                states+=count
    print("states through five heavies",states)
    n,bad=explore((2,2,3),0,(2,3,2))
    assert bad>0
    print("mispaired states and incorrect completed votes",n,bad)
