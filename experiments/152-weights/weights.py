"""Test which six-mark histograms can agree. Run with python run.py 152."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, permutations
from pathlib import Path


HERE = Path(__file__).resolve().parent


def write(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        data = csv.writer(stream,lineterminator="\n")
        data.writerow(header.split())
        data.writerows(rows)


def rotation(word):
    return min(word[i:]+word[:i] for i in range(6))


def representative(left,right,symbols):
    pairs = []
    for names in permutations(symbols):
        table = str.maketrans(symbols,"".join(names))
        pairs.append(tuple(sorted(rotation(w.translate(table)) for w in (left,right))))
    return min(pairs)


def patterns():
    for pattern in ("42","222","33"):
        symbols = "012"[:len(pattern)]
        seed = "".join(k*int(c) for k,c in zip(symbols,pattern,strict=True))
        words = {rotation("".join(row)) for row in permutations(seed)}
        groups = defaultdict(list)
        for w in words:
            groups[tuple(sorted(zip(w,w[1:]+w[0])))].append(w)
        collisions = Counter(representative(x,y,symbols)
                             for group in groups.values() for x,y in combinations(group,2))
        for (x,y),count in sorted(collisions.items()):
            yield pattern,len(words),count,x,y


def powers(n):
    # Integer coordinates in 1, beta, beta^2. Only sums and differences
    # are used after packing, never multiplication of two packed values.
    base = 1<<80
    a,b,c = 1,0,0
    total = 0
    weights = []
    for _ in range(3*n+1):
        total += abs(a)+abs(b)+abs(c)
        weights.append(a+base*(b+base*c))
        a,b,c = c,a,b-c
    assert 16*total<base
    assert weights[2]+weights[3]==weights[1]+weights[5]==1
    return weights


def rings(n):
    # Smallest binary mask in each rotation class has a mark at zero.
    for tail in combinations(range(1,n),5):
        m = 1+sum(1<<i for i in tail)
        if all(m<=(m>>i | (m&((1<<i)-1))<<(n-i)) for i in tail):
            yield m


def marks(n,m):
    return [j for j in range(n) if m>>j&1]


def register(n,m,p):
    h = [0]*n
    points = marks(n,m)
    for j in range(2*n):
        for i in points:
            h[(i+j)%n] += p[j]
        yield tuple(h)


def lag_counts(n,m,p):
    points = marks(n,m)
    levels = {i:sum(p[(i-j)%n] for j in points) for i in points}
    return Counter(((i-j)%n,u,v) for i,u in levels.items() for j,v in levels.items())


def example(a,b,c):
    d = b+c-a
    for word in ((c,a,d,a,b,d),(a,d,c,a,b,d)):
        n = sum(word)
        positions = [sum(word[:i]) for i in range(6)]
        yield min(sum(1<<((i-j)%n) for i in positions) for j in positions)


def windows(n,m,p):
    # Formal exponentials are dictionaries keyed by their exponents.
    bits = [(m>>i)&1 for i in range(n)]
    h = [(0,)*n,*register(n,m,p)]
    extra = [(0,)*n,*register(n,m,p[n:])]
    points = marks(n,m)
    for t in range(1,2*n):
        left = Counter(h[t+1])
        left.subtract(h[t])
        left.subtract(h[t+1][i]-bits[i] for i in range(n))
        left.update(h[t][i]-bits[i] for i in range(n))
        right = Counter()
        by_bits = defaultdict(Counter)
        for i in range(n):
            j = (i-t)%n
            bit = bits[i],bits[j]
            if bit==(1,1):
                z = h[t][i]-1
                right.update((z+1+p[t],z))
                right.subtract((z+1,z+p[t]))
            # Common scaling by 1-beta^n. For reverse directions
            # interchange i,j before using the corresponding projection.
            scaled = h[t][i]-extra[t][i]
            projected = h[n][i]-sum(p[t+(j-k)%n] for k in points)
            assert scaled==projected
            by_bits[bit][scaled] += 1
        assert left==right
        assert sum(v.total() for v in by_bits.values())==n
        yield by_bits


def challenge(a,b,c):
    n = 3*(b+c)
    p = powers(n)
    x,y = sorted(example(a,b,c))
    equal = list(windows(n,x,p))==list(windows(n,y,p))
    d = b+c-a
    assert equal==(1-p[b-a]-p[b]+p[d]==0)
    return x,y


def census(n,control=False):
    p = powers(n)
    sample = challenge(4,5,13) if control else rings(n)
    full = defaultdict(list)
    for m in sample:
        # The last width of the first lap is necessary for either test.
        values = [0]*n
        for i in marks(n,m):
            for j in range(n):
                values[(i+j)%n] += p[j]
        full[tuple(sorted(values))].append(m)
    single = one = 0
    survivors = []
    for group in full.values():
        single += len(group)*(len(group)-1)//2
        if len(group)<2:
            continue
        first = defaultdict(list)
        for m in group:
            data = register(n,m,p)
            key = tuple(tuple(sorted(next(data))) for _ in range(n))
            first[key].append(m)
        for block in first.values():
            one += len(block)*(len(block)-1)//2
            if len(block)<2:
                continue
            both = defaultdict(list)
            for m in block:
                key = tuple(tuple(sorted(row)) for row in register(n,m,p))
                both[key].append(m)
            for joint in both.values():
                for x,y in combinations(sorted(joint),2):
                    assert lag_counts(n,x,p)==lag_counts(n,y,p)
                    survivors.append(f"{x}-{y}")
    count = sum(map(len,full.values()))
    return (n,"control" if control else "all",count,single,one,len(survivors),
            " ".join(sorted(survivors)))


def run():
    for case in ((1,2,3),(2,3,5),(3,4,8)):
        challenge(*case)
    write("patterns","labels rings pairs first second",patterns())
    rows = [census(n) for n in (*range(6,28),36)]
    rows.append(census(54,True))
    write("unrestricted","n set rings width_n first_lap first_two masks",rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
