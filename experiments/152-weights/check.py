"""Independent checks of the marked-level argument and the fixed beta census."""
from collections import Counter, defaultdict
import csv
from itertools import accumulate, combinations, permutations
from math import comb, gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ZERO = (0,0,0)
ONE = (1,0,0)


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        yield from data


def check(data,*values):
    actual = next(data)
    assert actual==list(map(str,values)),(actual,values)


def partitions(prefix=(0,)):
    if len(prefix)==6:
        yield prefix
    else:
        for x in range(2+max(prefix)):
            yield from partitions((*prefix,x))


def rotations(w):
    for i in range(len(w)):
        yield w[i:]+w[:i]


def normalize(u,v):
    def code(w):
        labels = {}
        return "".join(labels.setdefault(x,str(len(labels))) for x in w)
    value = min(code(a+b) for x,y in ((u,v),(v,u)) for a in rotations(x) for b in rotations(y))
    return value[:6],value[6:]


def patterns():
    data = read("patterns","labels rings pairs first second")
    for pattern,u,v in (("42","000101","001001"),("222","010212","012021"),
                        ("33","001101","001011")):
        words = set()
        k = len(pattern)
        target = tuple(map(int,pattern))
        for row in partitions():
            if max(row)!=k-1:
                continue
            for names in permutations(range(k)):
                w = tuple(names[i] for i in row)
                if tuple(w.count(i) for i in range(k))==target:
                    words.add(min(rotations(w)))
        pairs = []
        for a,b in combinations(words,2):
            def adj(w):
                return Counter((w[i-1],w[i]) for i in range(6))
            if adj(a)==adj(b):
                pairs.append(normalize(a,b))
        assert set(pairs)=={normalize(u,v)}
        check(data,pattern,len(words),len(pairs),*pairs[0])
    assert next(data,None) is None


def add(u,v):
    return u[0]+v[0],u[1]+v[1],u[2]+v[2]


def sub(u,v):
    return u[0]-v[0],u[1]-v[1],u[2]-v[2]


def shift(u,k):
    # beta^3+beta^2=1, so beta^-1=beta+beta^2.
    a,b,c = u
    if k>=0:
        for _ in range(k):
            a,b,c = c,a,b-c
    else:
        for _ in range(-k):
            a,b,c = b,c+a,a
    return a,b,c


def circles(n):
    def gaps(rest,bound,word):
        if len(word)==6:
            if not rest and word==max(rotations(word)):
                yield tuple(accumulate(word[:-1],initial=0))
            return
        remaining = 5-len(word)
        for g in range(max(1,rest-bound*remaining),min(bound,rest-remaining)+1):
            yield from gaps(rest-g,bound,word+(g,))
    for g in range((n+5)//6,n-4):
        yield from gaps(n-g,g,(g,))


def mask(n,points):
    return min(sum(1<<((x-y)%n) for x in points) for y in points)


def level(i,n,points,powers):
    value = ZERO
    for j in points:
        value = add(value,powers[(i-j)%n])
    return value


def marked(n,points,powers):
    # The marked levels determine the width-n histogram and conversely
    # via the finite differences in the guide.
    return tuple(sorted(level(i,n,points,powers) for i in points))


def history(n,points,powers):
    # With F_(t-1) known, the projected readings at current marks
    # suffice to determine F_t. Accumulate only at those six sites.
    values = [ZERO]*6
    for t in range(2*n):
        for j,i in enumerate(points):
            if (i-t)%n in points:
                values[j] = add(values[j],powers[t])
        yield tuple(sorted(values))


def positions(a,b,c):
    m = b+c
    return ((0,c,c+a,m+c,m+c+a,2*m+a),(0,a,m,m+c,m+c+a,2*m+a))


def full_checks(n,points):
    # Construct each register by the one-step recurrence in the field.
    bits = [int(i in points) for i in range(n)]
    rows = [[ZERO]*n]
    for _ in range(2*n):
        row = [add((bit,0,0),shift(rows[-1][i-1],1)) for i,bit in enumerate(bits)]
        rows.append(row)
    for t in range(1,2*n):
        left = Counter(rows[t+1])
        left.subtract(rows[t])
        left.subtract(shift(u,1) for u in rows[t])
        left.update(shift(u,1) for u in rows[t-1])
        rhs = Counter()
        source = Counter(rows[t+1])
        source.subtract(rows[t])
        target = Counter(rows[t])
        target.subtract(shift(u,1) for u in rows[t-1])
        src,dst = Counter(),Counter()
        step = shift(ONE,t)
        for i,x in enumerate(rows[t]):
            a,b = bits[i],bits[(i-t)%n]
            if a:
                dst[x] += 1
                dst[sub(x,ONE)] -= 1
            if b:
                src[add(x,step)] += 1
                src[x] -= 1
            if a*b:
                rhs[add(x,step)] += 1
                rhs[sub(x,ONE)] += 1
                rhs[x] -= 1
                rhs[sub(add(x,step),ONE)] -= 1
        assert src==source and dst==target and rhs==left
    steady = rows[n]
    for l in range(1,n):
        for exponent in (l,l+n,l-n,l-2*n):
            seen = set()
            for i in range(n):
                j = (i-l)%n
                bit = bits[i],bits[j]
                seen.add(bit)
                value = sub(steady[i],shift(steady[j],exponent))
                x = rows[abs(exponent)][i if exponent>0 else j]
                scaled = sub(x,shift(x,n))
                if exponent<0:
                    scaled = sub(ZERO,shift(scaled,exponent))
                assert value==scaled
            assert seen<=set(((0,0),(1,0),(0,1),(1,1)))
    lags = Counter(((i-j)%n,steady[i],steady[j]) for i in points for j in points)
    return list(map(Counter,rows)),lags


def predict():
    expected = {}
    for a,b,c in ((1,2,3),(2,3,5),(3,4,8),(4,5,13)):
        n = 3*(b+c)
        X,Y = positions(a,b,c)
        left,x = full_checks(n,X)
        right,y = full_checks(n,Y)
        assert (left==right)==(x==y)==(n!=54)
        if n!=54:
            i,j = sorted([mask(n,X),mask(n,Y)])
            expected[n] = [f"{i}-{j}"]
    return expected


def census(n,data,expected,details):
    p = [shift(ONE,j) for j in range(2*n)]
    cases = positions(4,5,13) if n==54 else circles(n)
    groups = defaultdict(list)
    for row in cases:
        groups[marked(n,row,p)].append(row)
    count = sum(map(len,groups.values()))
    if n==54:
        assert count==2
    else:
        # Burnside count using the equal-length cycles of a rotation.
        fixed = 0
        for i in range(n):
            k = gcd(i,n)
            if 6%(n//k)==0:
                fixed += comb(k,6//(n//k))
        assert fixed==n*count
    single = lap = 0
    survivors = []
    for rows in groups.values():
        if len(rows)<2:
            continue
        values = {row:list(history(n,row,p)) for row in rows}
        for x,y in combinations(rows,2):
            single += 1
            if values[x][:n]==values[y][:n]:
                lap += 1
                if values[x]==values[y]:
                    i,j = sorted([mask(n,x),mask(n,y)])
                    survivors.append(f"{i}-{j}")
    check(data,n,"control" if n==54 else "all",count,single,lap,
          len(survivors)," ".join(sorted(survivors)))
    assert sorted(survivors)==expected.get(n,[]) and lap==len(survivors)
    if details:
        print("152",n,count,single,lap,len(survivors))
    return count


def verify(details):
    patterns()
    expected = predict()
    data = read("unrestricted","n set rings width_n first_lap first_two masks")
    total = sum(census(n,data,expected,details) for n in [*range(6,28),36])
    census(54,data,expected,details)
    assert next(data,None) is None
    print("152 verified three symbolic classes,",total,"rotation classes,",
          "three histogram ties and one failed extrapolation")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify("--details" in sys.argv)
