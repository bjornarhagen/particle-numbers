"""Compile an order test into a binary local monitor for a finite family."""
from itertools import combinations
from finish_contract import below


def monitor(words):
    codes=set(words)
    if not codes or any(below(x,y) or below(y,x) for x,y in combinations(codes,2)):
        raise ValueError("a proper prefix can be a complete message")
    start=(0,)*len(next(iter(codes)))
    terminal="flag"
    rules={}
    stack=[start]
    scheduled={start}
    while stack:
        x=stack.pop()
        if x in codes:
            continue
        for j in range(len(x)):
            y=tuple(a+(i==j) for i,a in enumerate(x))
            if any(below(y,c) for c in codes):
                if y not in codes and y not in scheduled:
                    scheduled.add(y)
                    stack.append(y)
                rules.setdefault(x,{})[j]=terminal if y in codes else y
    return (terminal if start in codes else start),rules


def works(codes):
    try:
        monitor(codes)
        return True
    except ValueError:
        return False


if __name__=="__main__":
    for M in (1,2,4,8,16):
        raw=[(3*w,) for w in range(M+1)]
        growing=[(3*w,w) for w in range(M+1)]
        blank=[(3*w,M-w) for w in range(M+1)]
        assert not works(raw) and not works(growing)
        root,rules=monitor(blank)
        print("M, waiting states, pair rules",M,len(rules),sum(map(len,rules.values())))
