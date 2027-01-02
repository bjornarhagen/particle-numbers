"""Exact reachability in every chamber, then test all observed progress tuples."""
from itertools import product
from functools import lru_cache
from sample_cost import cheaper, read
from one_view import weight
from contact_reduction import contact


@lru_cache(None)
def losses(x,enabled):
    root=weight(x)
    todo=[x]
    seen={x}
    terminal=set()
    while todo:
        y=todo.pop()
        nxt=[z for h in enabled if (z:=contact(y,h,h)) is not None]
        if not nxt:
            terminal.add(weight(y))
        for z in nxt:
            if z not in seen:
                seen.add(z)
                todo.append(z)
    assert len(terminal)==1
    return sorted({root-weight(z) for z in seen})


if __name__=="__main__":
    cases=0
    for x in product(range(3),repeat=4):
        vals=[losses(y,(0,) if j<2 else (0,2)) for j,y in enumerate(cheaper(x))]
        final=tuple(max(v) for v in vals)
        for y in product(*vals):
            assert read(weight(x),y)==(x if y==final else None)
            cases+=1
    print("progress checks",cases)
