"""243. Look for simultaneous responses, learning forbidden intervals."""
from fractions import Fraction

import adaptive as a


OLD8 = [(1,1),(6,1),(7,3),(8,3),(9,8),(10,2),(10,3),(10,9)]
OLD9 = [(6,1),(7,3),(8,3),(8,5),(9,1),(9,8),(10,1),(10,3),(10,8)]


def selected(menu):
    return sum(1<<a.PAIRS.index(i) for i in menu)


def point(offset,L):
    return [(-v,b-v) for v,b in zip(offset,L,strict=True)]


def offending(menu,box,L):
    return a.difference(menu,[(-hi,b-lo) for (lo,hi),b in zip(box,L)])


def exclude(menu,offset,L):
    """Try to enlarge an excluded point to a box by relaxing constraints."""
    box = [(0,b) if not menu>>j&1 else (v,v)
           for j,(b,v) in enumerate(zip(L,offset))]
    assert offending(menu,box,L) is None
    for j in a.bits(menu):
        lo,hi = box[j]
        for p in range(lo):
            box[j] = (p,hi)
            if offending(menu,box,L) is None:
                lo = p
                break
        for q in range(L[j],hi,-1):
            box[j] = (lo,q)
            if offending(menu,box,L) is None:
                hi = q
                break
        box[j] = lo,hi
    assert offending(menu,box,L) is None
    return box


def proposal(L,first,forbidden,interior):
    """Divide the complement of a violated box by its first missed interval."""
    def visit(space):
        # Try the closest available values to the initial proposal.
        x = [min(d,key=lambda k:abs(k-v)) for d,v in zip(space,first)]
        cut = None
        for clause in forbidden:
            options = []
            for j,(lo,hi) in clause.items():
                if not lo<=x[j]<=hi:
                    break
                outside = [v for v in space[j] if not lo<=v<=hi]
                if outside:
                    options.append((j,outside))
            else:
                if not options:
                    return None
                if cut is None or len(options)<len(cut):
                    cut = options
        if cut is None:
            return x
        rest = space.copy()
        for j,choices in cut:
            old = rest[j]
            rest[j] = choices
            y = visit(rest)
            if y is not None:
                return y
            rest[j] = [v for v in old if v not in choices]
        return None
    return visit([list(range(b+1)) if interior else sorted({0,b}) for b in L])


def values(seq):
    return " ".join(map(str,seq))


def describe(x):
    return " ".join(f"{j}={v}" for j,v in enumerate(x) if v)


def solve(r):
    source = next(row for row in a.source("search")
                  if row["kind"]=="best" and int(row["budget"])==r)
    menu = [tuple(map(int,p.split("."))) for p in source["pairs"].split()]
    mu = Fraction(source["separation"])
    L = [int(w*mu) for w in a.WEIGHTS]
    old = [a.coordinates(x) for x in a.source("witnesses") if int(x["budget"])==r]
    seeds = [v for v in old if sum(map(abs,v))<=12]
    seeds += [v for v in a.UNITS if a.dot(v,a.W)]
    first = [(10,9)] if r==8 else [(8,3),(8,4),(8,5)]

    def endpoints(reverse):
        return [v if a.PAIRS[j] in reverse else 0 for j,v in enumerate(L)]

    preferred = endpoints(first)
    forbidden = []
    attempts = []
    shifts = []

    def record(kind,idx,x,fail,comparison=""):
        boxinfo = pairs = ""
        if fail is not None:
            box = exclude(fail,x,L)
            partial = {j:v for j,v in enumerate(box) if v!=(0,L[j])}
            forbidden.append(partial)
            forbidden.append({j:(L[j]-hi,L[j]-lo) for j,(lo,hi) in partial.items()})
            pairs = a.code(a.PAIRS[i] for i in a.bits(fail))
            boxinfo = " ".join(f"{j}={lo}:{hi}" for j,(lo,hi) in partial.items())
        attempts.append([r,kind,idx,describe(x),pairs,boxinfo,comparison])

    prior = [([],OLD8)] if r==8 else [([],menu),([(8,3)],OLD9)]
    for j,(signs,items) in enumerate(prior,1):
        rival = selected(items)
        witness = a.difference(rival,point(preferred,L))
        record("old",j,endpoints(signs),rival,values(witness) if witness else "none")

    x = preferred
    phase = "first"
    n = ""
    tries = 0
    for tries in range(1,41):
        fail,ds = a.search(r,point(x,L),seeds)
        record(phase,tries,x,fail)
        print("243",r,phase,tries,"count",len(ds),"failed menu",attempts[-1][4],flush=True)
        if fail is None:
            tables = [a.lifted(d) for d in ds]
            n = max(69,a.center(tables)+22)
            for j,(d,t) in enumerate(zip(ds,tables),1):
                assert a.dot(t,a.W_ORDER)==a.dot(d,a.W)!=0
                assert all(a.dot(t,col)==a.dot(d,row) for col,row in zip(a.TAPS_ORDER,a.ROWS))
                assert any(100*abs(a.dot(d,a.RAW[k]))>99*mu*k[0]**2*k[1] for k in menu)
                shifts.append([r,j,a.dot(d,a.W),values(d),values(t)])
            state = "endpoint" if all(v in (0,b) for v,b in zip(x,L)) else "interior"
            break

        x = proposal(L,preferred,forbidden,False)
        phase = "endpoint"
        if x is None:
            x = proposal(L,preferred,forbidden,True)
            phase = "interior"
        if x is None:
            state = "excluded"
            break
    else:
        state = "open"
    no_endpoints = int(proposal(L,preferred,forbidden,False) is None)
    success = describe(x) if shifts else ""
    return attempts,[r,state,tries,no_endpoints,success,len(shifts),n],shifts


def main():
    attempts,coverage,shifts = [],[],[]
    for r in (8,9):
        records,result,pool = solve(r)
        attempts.extend(records)
        coverage.append(result)
        shifts.extend(pool)
    a.save("attempts","budget test id offset menu box first_against_old",attempts)
    a.save("coverage","budget outcome attempts no_endpoints offset count start",coverage)
    a.save("shifts","budget id deltaW counts edges",shifts)


if __name__=="__main__":
    main()
