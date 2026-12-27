"""Six marked positions and their complete three-point counts. Run python run.py 134."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, combinations_with_replacement
from pathlib import Path


HERE = Path(__file__).resolve().parent
OVERLAPS = "D_off sum squares B"
SIZES = ("n orbits lag_pairs same earlier ties mirror_ties tied_masks "
         "max_word max_cube max_delay X Y decoded")
CONTROLS = "n marks spacing X Y word cube quartet_X quartet_Y decoded"


def moments(row):
    return sum(row),sum(x*x for x in row)


def pack(values):
    return "".join(map(str,values))


def overlaps():
    b = defaultdict(list)
    for row in combinations_with_replacement(range(1,5),6):
        b[moments(row)].append(pack(row))
    for row in combinations_with_replacement(range(2,5),5):
        key = moments(row+(6,))
        yield pack(row),*key," ".join(b[key])


def marks(x):
    while x:
        low = x&-x
        yield low.bit_length()-1
        x -= low


def minimum(x,n):
    y = x+(x<<n)
    return min((y>>i)%(1<<n) for i in marks(x))


def rings(n):
    for positions in combinations(range(1,n),5):
        x = 1+sum(1<<i for i in positions)
        if x==minimum(x,n):
            yield x


def distances(x,n):
    p = tuple(marks(x))
    return tuple(sorted((j-i)%n for i in p for j in p if i!=j))


def profiles(x,n):
    # Exact words with marked endpoints and ordered triples rooted at their
    # first mark. Repetitions of a position are already covered by pair counts.
    words,triples = [],[]
    double = x+(x<<n)
    for i in marks(x):
        w = (double>>i)%(1<<n)
        offsets = list(marks(w-1))
        for j in offsets:
            words.append(w%(1<<(j+1)))
        triples.extend((b,a) for a,b in combinations(offsets,2))
    return sorted(words),sorted(triples)


def split(left,right):
    words,triples = left
    other,second = right
    w = next(min(a,b).bit_length() for a,b in zip(words,other,strict=True) if a!=b)
    q = next((min(a,b)[0]+1 for a,b in zip(triples,second,strict=True) if a!=b),None)
    return w,q


def decode(x,n):
    bits = [(x>>j)&1 for j in range(n)]
    state = bits[:]
    values = [0,sum(bits)]
    def count(a,b):
        return sum(bits[i]*bits[(i+a)%n]*bits[(i+b)%n] for i in range(n))
    for w in range(1,n):
        for i in range(n):
            state[i] = 7*state[i]+bits[i-w]
        values.append(sum(t*t*t for t in state))
        p,q,v = values[-3:]
        z,mod = divmod(v-344*q+343*p,3*7**w)
        c = z%7
        assert mod==0 and c==count(w,w)
        z,mod = divmod(z-c*(1+7**w),14)
        assert mod==0
        for j in range(1,w):
            z,digit = divmod(z,7)
            assert digit==count(j,w)
        assert z==0
    return values


def compare(n):
    grouped = defaultdict(list)
    for x in rings(n):
        grouped[distances(x,n)].append(x)
    same = earlier = mirrors = 0
    ties = []
    max_word = max_cube = max_delay = None
    example = None
    values = {}
    orbits = 0
    for group in grouped.values():
        orbits += len(group)
        if n<=16:
            values.update((x,decode(x,n)) for x in group)
        if len(group)<2:
            continue
        data = {x:profiles(x,n) for x in group}
        for x,y in combinations(sorted(group),2):
            w,q = split(data[x],data[y])
            max_word = max(max_word or 0,w)
            if n<=16:
                assert q==next((i for i in range(n+1) if values[x][i]!=values[y][i]),None)
            if q is None:
                ties.append((x,y))
                reflected = sum(1<<((-j)%n) for j in marks(x))
                mirrors += int(minimum(reflected,n)==y)
            else:
                assert w<=q
                if w<q:
                    earlier += 1
                else:
                    same += 1
                max_delay = max(max_delay or 0,q-w)
                if max_cube is None or q>max_cube or (q==max_cube and (x,y)<example):
                    max_cube = q
                    example = x,y
    if n>16 and example:
        x,y = example
        values = {i:decode(i,n) for i in example}
        assert next(j for j in range(n+1) if values[x][j]!=values[y][j])==max_cube
    pairs = " ".join(f"{x}:{y}" for x,y in sorted(ties))
    return (n,orbits,same+earlier+len(ties),same,earlier,len(ties),mirrors,pairs,
            max_word,max_cube,max_delay,*(example or (None,None)),len(values))


def controls():
    for n,d,x,y in [*((12*d,d,315,441) for d in (1,2,3,10,137)),(14,1,635,889)]:
        a,b = (sum(1<<(d*i) for i in marks(v)) for v in (x,y))
        assert minimum(a,n)!=minimum(b,n) and distances(a,n)==distances(b,n)
        w,q = split(profiles(a,n),profiles(b,n))
        def count(t):
            return sum(all(t>>((i+d*j)%n)&1 for j in (1,2,4)) for i in marks(t))
        use = int(n<=120)
        if use:
            assert decode(a,n)==decode(b,n)
        yield n,a.bit_count(),d,a,b,w,q,count(a),count(b),use


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        for row in rows:
            assert len(row)==len(header.split())
            out.writerow(row)


if __name__=="__main__":
    save("overlaps",OVERLAPS,overlaps())
    save("sizes",SIZES,(compare(n) for n in range(6,31)))
    save("controls",CONTROLS,controls())
    print("134  Recorded overlap moments, 25 ring sizes and six controls.")
