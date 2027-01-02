"""Replay a smaller complete local history inside a larger preparation."""
from itertools import product
from contact_reduction import contact
from one_view import prepare, weight


def histories(x,y):
    old=weight(y)-weight(x)
    states={(x,y)}
    done=set()
    while states:
        a,b=states.pop()
        if (a,b) in done:
            continue
        done.add((a,b))
        count=0
        for h in (0,2):
            p=contact(a,h,h)
            if p is not None:
                q=contact(b,h,h)
                assert q is not None and weight(q)-weight(p)==old
                states.add((p,q))
                count+=1
        if not count:
            assert all(contact(a,h,h) is None for h in (0,2))
    return len(done)


if __name__=="__main__":
    cases=states=0
    for x in product(range(3),repeat=4):
        y=tuple(a*2 for a in x)
        if not any(x):
            continue
        for p,q in zip(prepare(x),prepare(y)):
            states+=histories(p,q)
            cases+=1
    print("paired chamber checks, state pairs",cases,states)
