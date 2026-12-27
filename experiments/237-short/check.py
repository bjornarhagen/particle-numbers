"""237. Check the exclusions directly from the two lists of signed gaps."""
import csv
from collections import Counter
from functools import lru_cache
from pathlib import Path


if not __debug__:
    raise SystemExit("Run with assertions enabled.")


BASE = Path(__file__).resolve().parent
SCORE = {6:0,7:350,8:300,9:192,10:150}
ALL = [(s,t) for s in range(1,11) for t in range(1,s+1)]
EIGHT = [(1,1),(6,1),(7,3),(8,3),(9,1),(9,8),(10,3),(10,10)]
MENUS = {
    7:[(7,2),(7,3),(8,5),(8,8),(10,3),(10,7),(10,10)],
    8:EIGHT,
    9:EIGHT[:-1]+[(10,1),(10,8)],
    10:[(1,1),(6,1),(7,3),(8,1),(8,3),(9,1),(9,7),(10,1),(10,3),(10,8)]
}


def read(name):
    with (BASE/f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def integers(seq):
    return list(map(int,seq.split()))


def count(ring):
    assert any(g>0 for g in ring)
    binary = []
    for g in ring:
        assert 11<=abs(g)<=18
        pattern = [1,0,1,0,0,0,1]
        binary.extend(pattern if g>0 else pattern[::-1])
        binary.extend([0]*(abs(g)-7))
    n = len(binary)
    assert n>=11
    # The independent winding formula uses the binary triple counts.
    cycle = binary+binary[:10]
    w = sum((cycle[j+2]-cycle[j+s-2])*cycle[j+s]
            for j in range(n) if cycle[j] for s in (6,8,9))
    partial = [0]
    for v in cycle:
        partial.append(partial[-1]+v)
    # Group repeated runs of endpoint counts on the actual ring.
    profiles = Counter(tuple(partial[i]-partial[i-s] for s in range(1,11))
                       for i in range(10,n+10))
    Y = {(s,t):sum(v*h[s-1]**2*h[t-1] for h,v in profiles.items()) for s,t in ALL}
    return n,w,Y


def inspect_pair(row,pad=()):
    results = []
    for side in ("left","right"):
        ring = integers(row[side])
        n,w,Y = count(ring)
        assert n==int(row["n"]) and w==int(row["W_"+side])
        assert [Y[k] for k in ALL]==integers(row["Y_"+side])
        if pad:
            pos = max(j for j,g in enumerate(ring) if g>0)
            N,W,Z = count(ring[:pos]+list(pad)+ring[pos:])
            assert N==n+sum(pad)
            assert W==w+sum(g not in (12,13) for g in pad)
            results.append((W,Z))
        results.append((w,Y))
    assert results[0][0]!=results[len(results)//2][0]
    if pad:
        assert all(results[0][1][k]-results[2][1][k]==results[1][1][k]-results[3][1][k]
                   for k in ALL)
    return {k:abs(results[0][1][k]-results[len(results)//2][1][k]) for k in ALL}


def possible(k,den,values):
    """Test set cover of all emitted pairs with at most k readings."""
    def recognizes(v,s,t):
        if not den:
            return bool(v[s,t])
        return den*v[s,t]>s*s*t

    masks = {sum(1<<i for i,v in enumerate(values) if recognizes(v,s,t)) for s,t in ALL}
    # A column contained in another can be replaced without spending extra.
    good = [x for x in masks if not any(x!=y and x|y==y for y in masks)]
    groups = [[x for x in good if x&(1<<i)] for i in range(len(values))]
    order = sorted(range(len(groups)),key=lambda i:len(groups[i]))
    links = []
    for row in groups:
        union = 0
        for x in row:
            union |= x
        links.append(union)

    @lru_cache(None)
    def feasible(remaining,budget):
        if not remaining:
            return True
        if not budget:
            return False
        # Pack examples requiring different readings. Each chosen example
        # rules out all those reachable by one of its possible columns.
        lower = 0
        active = remaining
        for j in order:
            if active&(1<<j):
                if not groups[j]:
                    return False
                if not lower:
                    choice = j
                lower += 1
                active &= ~links[j]
                if lower>budget:
                    return False
                if not active:
                    break
        return any(feasible(remaining&~sensor,budget-1) for sensor in groups[choice])
    return feasible((1<<len(values))-1,k)


def verify():
    summary,targets = read("coverage"),read("controls")
    pairs = read("pairs")
    assert len(summary)==len(targets)==5
    assert {int(r["budget"]) for r in pairs}==set(SCORE)
    for (k,den),s,c in zip(SCORE.items(),summary,targets,strict=True):
        assert s["budget"]==c["budget"]==str(k)
        assert s["mu"]==(f"1/{den}" if den else "0")
        rows = [row for row in pairs if int(row["budget"])==k]
        assert len(rows)==int(s["count"])
        n = max(int(r["n"]) for r in rows)
        assert int(s["largest"])==n
        reductions = []
        values = []
        for i,row in enumerate(rows,1):
            assert int(row["id"])==i
            pad = (18,) if k==10 else (11,11) if i==1 else ()
            v = inspect_pair(row,pad)
            values.append(v)
            if den:
                reductions.append(any(100*den*v[a,b]>99*a*a*b for a,b in MENUS[k]))
        assert not possible(k if k<10 else 55,den,values)
        assert s["excludes"]=="1"
        assert c["reduced_error"]==("1" if k!=6 else "") and all(reductions)
        if k==10:
            assert [int(r["n"]) for r in rows]==[49,51,52]
            assert all(all(den*v[a,b]<=a*a*b for a,b in ALL) for v in values)
            # n=69,70 via one extra +18. All n>=71 via the shortest pair.
            assert inspect_pair(rows[0],(11,11))==values[0]
            assert s["start"]=="69" and c["by69"]=="1" and c["padded"]=="3"
        else:
            start = max(n+22,69)
            assert int(s["start"])==start and c["by69"]=="" and c["padded"]=="1"
            for bound in (10000,50000,100000):
                assert int(c[f"by{bound}"])==int(start<=bound)
    print(f"237: {len(pairs)} literal pairs, all 55 readings and exclusions verified")
    print("Sufficient lengths:",*[s["start"] for s in summary])


if __name__=="__main__":
    verify()
